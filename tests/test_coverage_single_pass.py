"""One read of the source alignment per (sample, seed) for every target coverage.

`samtools view -s SEED.FRAC` keeps a read when a hash of its name and the seed
falls below FRAC, so for one seed a lower fraction keeps a subset of what a
higher one keeps. That nesting is what lets one pass over the source feed
every target's subsampler, and it is checked here on a synthetic BAM rather
than assumed. The single pass is then checked against what one separate
`samtools view -s` pass per target writes over the same regions, record for
record.

Every alignment here is built in a temporary directory from synthetic contigs
``ctgC``, ``ctgA`` and ``ctgB`` -- in that header order, which is not the
alphabet's -- so nothing assumes a genome or a contig naming scheme. The
tests that run samtools are skipped when it is absent, and fail instead under
SNP_PIPELINE_REQUIRE_TOOLS=1; every one is bounded in time, so a pass that
never ends fails rather than hangs.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import os
import random
import shutil
import subprocess
import threading
from pathlib import Path

import pytest

from conftest import REQUIRE_TOOLS_ENV, required_tool
from snp_pipeline import coverage_single_pass as single_pass
from snp_pipeline.alignment_header import (
    SAM_SPEC_VERSION,
    coordinate_sorted_header,
    header_problems,
)
from snp_pipeline.benchmark.stratifications import BedInterval
from snp_pipeline.coverage import (
    CoverageMeasurement,
    alignment_index_path,
    coverage_metadata_path,
    parse_bedcov_output,
    samtools_subsample_argument,
)
from snp_pipeline.coverage_single_pass import (
    COMPLETE,
    FOREIGN,
    MISMATCH,
    MISSING,
    PARTIAL,
    PG_ID,
    PLAN_FIELDS,
    READ_SELECTION,
    SIDECAR_SCHEMA_VERSION,
    CoverageTarget,
    FileIdentity,
    GroupResources,
    PassCommands,
    PassTerminated,
    SinglePassGroup,
    check_bed_contigs,
    group_threads,
    main,
    output_record,
    output_state,
    parse_output_option,
    plan_identity,
    planned_identities,
    prepare_single_pass_group,
    single_pass_header,
    source_key,
)
from snp_pipeline.errors import CoveragePreparationError, InputValidationError

pytestmark = pytest.mark.usefixtures("bounded_run")

# In header order; not alphabetical, so an order taken from names would show.
CONTIGS = {"ctgC": 6000, "ctgA": 5000, "ctgB": 3000}
READ_LENGTH = 50
INSERT = 200
TEMPLATES = 4000
# ctgB is left out, only part of ctgA is in, and the BED lists ctgA before ctgC,
# against the header's order.
CALLING_BED = "ctgA\t1000\t4000\nctgC\t0\t6000\n"
CALLING_BED_BASES = 9000
RESOURCES = GroupResources(decode_threads=1, encode_threads=1, memory_gb_per_output=0.5)


# -- a synthetic source ---------------------------------------------------------------


def _write_reference(path: Path, rng: random.Random, samtools: str) -> dict[str, str]:
    sequences = {
        name: "".join(rng.choice("ACGT") for _ in range(length))
        for name, length in CONTIGS.items()
    }
    with path.open("w", encoding="ascii") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start : start + 60] + "\n")
    subprocess.run([samtools, "faidx", str(path)], check=True)
    return sequences


def _build_source(directory: Path, samtools: str) -> dict[str, Path]:
    """A coordinate-sorted, indexed BAM of read pairs whose header, like many a
    full-coverage alignment's, says SO:unsorted and has no M5."""
    rng = random.Random(7)
    reference = directory / "reference.fa"
    sequences = _write_reference(reference, rng, samtools)
    records: list[tuple[int, int, str]] = []
    order = {name: index for index, name in enumerate(CONTIGS)}
    for number in range(TEMPLATES):
        contig = rng.choice(list(CONTIGS))
        start = rng.randint(1, CONTIGS[contig] - INSERT)
        mate = start + INSERT - READ_LENGTH
        name = f"tpl{number:05d}"
        for position, flag, mate_position, tlen in (
            (start, 99, mate, INSERT),
            (mate, 147, start, -INSERT),
        ):
            bases = sequences[contig][position - 1 : position - 1 + READ_LENGTH]
            line = (
                f"{name}\t{flag}\t{contig}\t{position}\t60\t{READ_LENGTH}M\t=\t{mate_position}\t"
                f"{tlen}\t{bases}\t{'I' * READ_LENGTH}\tRG:Z:rg1"
            )
            records.append((order[contig], position, line))
    records.sort(key=lambda record: (record[0], record[1]))
    sam = directory / "source.sam"
    with sam.open("w", encoding="ascii") as handle:
        handle.write(f"@HD\tVN:{SAM_SPEC_VERSION}\tSO:unsorted\n")
        for name, length in CONTIGS.items():
            handle.write(f"@SQ\tSN:{name}\tLN:{length}\n")
        handle.write("@RG\tID:rg1\tSM:sampleX\n")
        handle.write("@PG\tID:aligner\tPN:aligner\tCL:aligner --synthetic\n")
        for _, _, line in records:
            handle.write(line + "\n")
    source = directory / "source.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(source), str(sam)], check=True)
    subprocess.run([samtools, "index", str(source)], check=True)
    regions = directory / "calling.bed"
    regions.write_text(CALLING_BED, encoding="ascii")
    return {"source": source, "reference": reference, "regions": regions}


@pytest.fixture(scope="module")
def source_files(tmp_path_factory, samtools) -> dict[str, Path]:
    return _build_source(tmp_path_factory.mktemp("source"), samtools)


@pytest.fixture()
def own_source(tmp_path_factory, source_files) -> dict[str, Path]:
    """A copy of the source a test may touch, rebuild or point elsewhere."""
    directory = tmp_path_factory.mktemp("own_source")
    copied = {}
    for name, path in source_files.items():
        copied[name] = Path(shutil.copy2(path, directory / path.name))
    shutil.copy2(f"{source_files['source']}.bai", directory / "source.bam.bai")
    shutil.copy2(f"{source_files['reference']}.fai", directory / "reference.fa.fai")
    return copied


@pytest.fixture()
def shim_dir(tmp_path_factory) -> Path:
    """Outside tmp_path: the shim's log spells the pass's scratch directory, and
    the conftest guard reads every file under tmp_path as a record."""
    return tmp_path_factory.mktemp("shim")


def _shim(directory: Path, samtools: str, *, reheader_noop: bool = False) -> tuple[Path, Path]:
    """A samtools that logs every invocation and runs the real one. With
    FAIL_OUTPUT_MATCH set, a writer whose -o names a matching path fails; with
    ``reheader_noop``, reheader passes its input through unchanged."""
    log = directory / "samtools.log"
    log.write_text("", encoding="utf-8")
    shim = directory / ("samtools-noop-reheader" if reheader_noop else "samtools-shim")
    noop = 'if [[ "$1" == reheader ]]; then exec cat; fi\n' if reheader_noop else ""
    shim.write_text(
        "#!/usr/bin/env bash\n"
        f'printf "%s\\n" "$*" >> "{log}"\n'
        f"{noop}"
        'if [[ -n "${FAIL_OUTPUT_MATCH:-}" && " $* " == *" -o "*"${FAIL_OUTPUT_MATCH}"* ]]; then\n'
        '  echo "injected writer failure" >&2\n'
        "  exit 3\n"
        "fi\n"
        f'exec "{samtools}" "$@"\n',
        encoding="utf-8",
    )
    shim.chmod(0o755)
    return shim, log


def _group(
    files: dict[str, Path],
    output_dir: Path,
    targets: tuple[float, ...] = (2.0, 5.0, 10.0),
    *,
    seed: int = 42,
    regions: Path | None = None,
    record: Path | None = None,
    resources: GroupResources = RESOURCES,
) -> SinglePassGroup:
    return SinglePassGroup(
        sample_id="sampleX",
        source_alignment=files["source"],
        reference_fasta=files["reference"],
        regions_bed=regions or files["regions"],
        seed=seed,
        targets=tuple(
            CoverageTarget(coverage, output_dir / f"sampleX.{coverage:g}x.seed{seed}.cram")
            for coverage in targets
        ),
        source_coverage_record=record or output_dir / "sampleX.source_coverage.json",
        resources=resources,
    )


def _body(*command: str) -> list[str]:
    completed = subprocess.run(command, check=True, capture_output=True, text=True)
    return completed.stdout.splitlines()


def _decoded(samtools: str, cram: Path) -> list[str]:
    # decode_md=0: a CRAM decoder otherwise adds MD and NM tags the records
    # never had, which would hide whether the records themselves are the same.
    return _body(samtools, "view", "--input-fmt-option", "decode_md=0", str(cram))


def _names(lines: list[str]) -> set[str]:
    return {line.split("\t", 1)[0] for line in lines}


def _logged(log: Path) -> list[str]:
    return log.read_text(encoding="utf-8").splitlines()


def _source_reads(log: Path, source: Path) -> list[str]:
    """The invocations that decode the source's records (not its header)."""
    return [
        line
        for line in _logged(log)
        if line.startswith("view ") and line.endswith(str(source)) and " -H " not in f" {line} "
    ]


def _source_bedcovs(log: Path, source: Path) -> list[str]:
    return [line for line in _logged(log) if line.startswith("bedcov ") and line.endswith(str(source))]


def _leftovers(directory: Path) -> list[str]:
    """What is left in an output directory besides lock files and the source record."""
    return sorted(
        path.name
        for path in directory.iterdir()
        if not path.name.endswith(".lock") and "source_coverage" not in path.name
    )


# -- the property the single pass rests on ---------------------------------------------


@pytest.mark.parametrize("seed", [42, 43])
def test_for_one_seed_a_lower_fraction_keeps_a_subset_of_a_higher_one(
    source_files, samtools, seed: int
) -> None:
    fractions = (0.05, 0.1, 0.2, 0.35, 0.5, 0.8)
    kept = [
        _names(_body(samtools, "view", "-s", samtools_subsample_argument(seed, fraction),
                     str(source_files["source"])))
        for fraction in fractions
    ]
    sizes = [len(names) for names in kept]
    assert sizes == sorted(sizes) and len(set(sizes)) == len(sizes), sizes
    for smaller, larger in zip(kept, kept[1:]):
        assert smaller <= larger
    # And a template is kept or dropped whole: both mates or neither.
    for fraction in fractions:
        lines = _body(samtools, "view", "-s", samtools_subsample_argument(seed, fraction),
                      str(source_files["source"]))
        assert len(lines) == 2 * len(_names(lines))


def test_another_seed_draws_other_reads(source_files, samtools) -> None:
    def drawn(seed: int) -> set[str]:
        return _names(_body(samtools, "view", "-s", samtools_subsample_argument(seed, 0.3),
                            str(source_files["source"])))

    assert drawn(42) != drawn(43)


# -- the single pass -------------------------------------------------------------------


def test_one_pass_writes_exactly_what_one_separate_pass_per_target_writes(
    source_files, samtools, tmp_path: Path
) -> None:
    """The equivalence the single pass must keep: per target, the records of
    its CRAM are those `samtools view -M -L <bed> -s SEED.FRAC` keeps from the
    source, in the same order, with the same fields."""
    group = _group(source_files, tmp_path / "out")
    report = prepare_single_pass_group(group, samtools=samtools)

    assert [record["target_coverage"] for record in report.written] == [2.0, 5.0, 10.0]
    counts = []
    for target, record in zip(group.targets, report.written):
        separate = _body(
            samtools, "view", "-M", "-L", str(source_files["regions"]),
            "-s", record["samtools_subsample_argument"], str(source_files["source"]),
        )
        assert separate, "the target draws no read at all: the comparison would be empty"
        assert _decoded(samtools, target.output_alignment) == separate
        counts.append(len(separate))
    assert counts == sorted(counts) and len(set(counts)) == 3


def test_the_source_is_decoded_once_through_the_largest_fraction(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    shim, log = _shim(shim_dir, samtools)
    group = _group(
        source_files, tmp_path / "out",
        resources=GroupResources(decode_threads=3, encode_threads=2, memory_gb_per_output=0.5),
    )
    report = prepare_single_pass_group(group, samtools=str(shim))

    (producer,) = _source_reads(log, source_files["source"])
    # Index-based iteration over the calling BED, not a stream of the file.
    assert f" -M -L {source_files['regions']} " in f" {producer} "
    # What no target keeps is dropped at once: the largest fraction, the 10x's.
    prefilter = samtools_subsample_argument(42, report.written[-1]["sampling_fraction"])
    assert f" -s {prefilter} " in f" {producer} "
    assert all(
        record["single_pass_group"]["prefilter_subsample_argument"] == prefilter
        for record in report.written
    )
    assert producer.startswith("view -@ 3 ")
    writers = [line for line in _logged(log) if line.startswith("view ") and " -C " in line]
    assert len(writers) == 3 and all(line.startswith("view -@ 2 ") for line in writers)


def test_outputs_are_coordinate_sorted_with_an_m5_on_every_sq_and_the_pass_s_pg(
    source_files, samtools, tmp_path: Path
) -> None:
    source_header = _body(samtools, "view", "-H", str(source_files["source"]))
    assert any("SO:unsorted" in line for line in source_header)
    assert not any("M5:" in line for line in source_header)

    group = _group(source_files, tmp_path / "out")
    prepare_single_pass_group(group, samtools=samtools)

    order = {name: index for index, name in enumerate(CONTIGS)}
    for target in group.targets:
        header = _body(samtools, "view", "-H", str(target.output_alignment))
        (hd,) = [line for line in header if line.startswith("@HD")]
        assert "\tSO:coordinate" in hd
        sq = [line for line in header if line.startswith("@SQ")]
        assert [line.split("\t")[1] for line in sq] == [f"SN:{name}" for name in CONTIGS]
        assert all("\tM5:" in line for line in sq)
        assert header_problems("\n".join(header)) == []
        (pg,) = [line for line in header if f"\tID:{PG_ID}\t" in line]
        assert "\tPP:aligner\t" in pg and " -M -L " in pg and " -s 42." in pg
        keys = [
            (order[fields[2]], int(fields[3]))
            for fields in (line.split("\t") for line in _decoded(samtools, target.output_alignment))
        ]
        assert keys == sorted(keys)
        assert {fields for fields, _ in keys} == {order["ctgA"], order["ctgC"]}
        assert alignment_index_path(target.output_alignment).is_file()


def test_each_output_records_how_it_was_drawn(source_files, samtools, tmp_path: Path) -> None:
    group = _group(source_files, tmp_path / "out")
    report = prepare_single_pass_group(group, samtools=samtools)

    def bedcov(alignment: Path) -> CoverageMeasurement:
        return parse_bedcov_output(
            "\n".join(_body(samtools, "bedcov", str(source_files["regions"]), str(alignment)))
        )

    source = bedcov(source_files["source"])
    bed_sha256 = hashlib.sha256(source_files["regions"].read_bytes()).hexdigest()
    outputs = [str(target.output_alignment) for target in group.targets]
    source_stat = source_files["source"].stat()
    group_ids = set()
    for target in group.targets:
        record = json.loads(coverage_metadata_path(target.output_alignment).read_text())
        achieved = bedcov(target.output_alignment)
        assert record["schema_version"] == SIDECAR_SCHEMA_VERSION
        assert record["sample_id"] == "sampleX"
        assert record["read_selection"] == READ_SELECTION == "regions_bed"
        assert record["source_alignment"] == str(source_files["source"])
        assert record["source_size_bytes"] == source_stat.st_size
        assert record["source_mtime_ns"] == source_stat.st_mtime_ns
        assert record["reference_fasta"] == str(source_files["reference"])
        assert record["regions_bed"] == str(source_files["regions"])
        assert record["regions_bed_sha256"] == bed_sha256
        assert record["regions_bases"] == source.regions_bases == CALLING_BED_BASES
        assert record["downsampling_seed"] == 42
        assert record["target_coverage"] == target.coverage
        assert record["source_depth_sum"] == source.depth_sum
        assert record["source_coverage"] == pytest.approx(source.mean_coverage)
        assert record["sampling_fraction"] == pytest.approx(target.coverage / source.mean_coverage)
        assert record["samtools_subsample_argument"] == samtools_subsample_argument(
            42, record["sampling_fraction"]
        )
        assert record["achieved_depth_sum"] == achieved.depth_sum
        assert record["achieved_coverage"] == pytest.approx(achieved.mean_coverage)
        assert record["output_alignment"] == str(target.output_alignment)
        assert "output_cram" not in record
        assert record["output_index"] == str(alignment_index_path(target.output_alignment))
        assert record["output_size_bytes"] == target.output_alignment.stat().st_size
        assert record["header"]["sort_order"] == "coordinate"
        assert record["header"]["sq_lines_with_m5"] == record["header"]["sq_lines"] == 3
        single = record["single_pass_group"]
        assert [output["output_alignment"] for output in single["outputs"]] == outputs
        assert single["source_reads"] == 1
        group_ids.add(single["group_id"])
        assert record["tool_versions"]["samtools"] and record["tool_versions"]["htslib"]
        assert record["resources"] == {
            "decode_threads": 1,
            "encode_threads": 1,
            "memory_gb_per_output": 0.5,
            "threads": group_threads(1, 1, 3),
            "memory_gb": 1.5,
            "measurement_workers": group_threads(1, 1, 3),
        }
        assert record["commands"]["producer"] and record["commands"]["writer"]
    assert len(group_ids) == 1
    assert [record["output_alignment"] for record in report.written] == outputs


def test_a_target_equal_to_the_source_coverage_keeps_every_read_over_the_bed(
    source_files, samtools, tmp_path: Path
) -> None:
    probe = prepare_single_pass_group(
        _group(source_files, tmp_path / "probe", targets=(1.0,)), samtools=samtools
    )
    full = probe.source_coverage
    group = _group(source_files, tmp_path / "out", targets=(full,))

    prepare_single_pass_group(group, samtools=samtools)

    (target,) = group.targets
    every = _body(samtools, "view", "-M", "-L", str(source_files["regions"]),
                  str(source_files["source"]))
    assert _decoded(samtools, target.output_alignment) == every


# -- resuming ---------------------------------------------------------------------------


def test_a_complete_output_that_matches_the_plan_is_not_redone(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    group = _group(source_files, tmp_path / "out")
    prepare_single_pass_group(group, samtools=samtools)
    stamps = {
        path: path.stat().st_mtime_ns
        for target in group.targets
        for path in (target.output_alignment, target.output_index, target.metadata_path)
    }
    shim, log = _shim(shim_dir, samtools)

    report = prepare_single_pass_group(group, samtools=str(shim))

    assert report.written == []
    assert [Path(path) for path in report.reused] == [t.output_alignment for t in group.targets]
    assert _logged(log) == []
    assert {path: path.stat().st_mtime_ns for path in stamps} == stamps


def test_another_spelling_of_the_same_inputs_is_the_same_plan(
    source_files, samtools, tmp_path: Path, monkeypatch
) -> None:
    """A path written relative or absolute, or seen from the host or the
    container, names the same file: the plan is the same, and nothing is redone."""
    output_dir = tmp_path / "out"
    prepare_single_pass_group(_group(source_files, output_dir), samtools=samtools)
    monkeypatch.chdir(source_files["source"].parent)
    relative = {name: Path(os.path.relpath(path)) for name, path in source_files.items()}

    report = prepare_single_pass_group(
        dataclasses.replace(
            _group(relative, output_dir),
            source_coverage_record=output_dir / "sampleX.source_coverage.json",
        ),
        samtools=samtools,
    )

    assert report.written == [] and len(report.reused) == 3


def _changed(field: str, value: object) -> object:
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1
    return f"{value}-changed"


@pytest.mark.parametrize("field", PLAN_FIELDS)
def test_a_record_that_differs_from_the_plan_in_any_one_field_is_refused(
    source_files, samtools, tmp_path: Path, field: str
) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    prepare_single_pass_group(group, samtools=samtools)
    (target,) = group.targets
    record = json.loads(target.metadata_path.read_text())
    record[field] = _changed(field, record[field])
    target.metadata_path.write_text(json.dumps(record))

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)

    assert raised.value.code == "COVERAGE_OUTPUT_MISMATCH"
    message = str(raised.value)
    assert str(target.output_alignment) in message
    expected_state = FOREIGN if field == "schema_version" else MISMATCH
    assert f"({expected_state})" in message
    if field != "schema_version":
        assert field in message


@pytest.mark.parametrize("change", ["truncated", "extended"])
def test_a_cram_whose_size_is_not_its_record_s_is_refused(
    source_files, samtools, tmp_path: Path, change: str
) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    prepare_single_pass_group(group, samtools=samtools)
    (target,) = group.targets
    data = target.output_alignment.read_bytes()
    target.output_alignment.write_bytes(data[:-10] if change == "truncated" else data + b"x")

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)

    assert raised.value.code == "COVERAGE_OUTPUT_MISMATCH"
    assert "bytes" in str(raised.value)


def test_a_partial_output_is_redone_alone(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    group = _group(source_files, tmp_path / "out")
    prepare_single_pass_group(group, samtools=samtools)
    low, middle, high = group.targets
    middle.metadata_path.unlink()
    middle.output_alignment.unlink()
    kept = {t.output_alignment: t.output_alignment.stat().st_mtime_ns for t in (low, high)}
    shim, log = _shim(shim_dir, samtools)

    report = prepare_single_pass_group(group, samtools=str(shim))

    assert [record["output_alignment"] for record in report.written] == [
        str(middle.output_alignment)
    ]
    assert len(_source_reads(log, source_files["source"])) == 1
    assert {path: path.stat().st_mtime_ns for path in kept} == kept
    assert middle.metadata_path.is_file()


def test_a_present_alignment_without_its_index_is_partial(tmp_path: Path) -> None:
    target = CoverageTarget(5.0, tmp_path / "a.cram")
    identity = plan_identity(
        sample_id="s", seed=1, target_coverage=5.0, regions_sha256="x",
        source=FileIdentity(1, 1), reference=FileIdentity(1, 1),
    )
    assert output_state(target, identity)[0] == MISSING
    target.output_alignment.write_text("cram")
    assert output_state(target, identity)[0] == PARTIAL
    target.output_index.write_text("crai")
    assert output_state(target, identity)[0] == FOREIGN
    target.output_alignment.unlink()
    assert output_state(target, identity)[0] == PARTIAL


@pytest.mark.parametrize("record", [None, {"schema_version": "coverage-regional-cram-v1"}])
def test_an_alignment_drawn_by_something_else_is_refused_unless_forced(
    source_files, samtools, tmp_path: Path, record: dict | None
) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    (target,) = group.targets
    target.output_alignment.parent.mkdir(parents=True)
    target.output_alignment.write_text("an alignment from elsewhere")
    target.output_index.write_text("its index")
    if record is not None:
        target.metadata_path.write_text(json.dumps(record))

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)
    assert raised.value.code == "COVERAGE_OUTPUT_MISMATCH" and "(foreign)" in str(raised.value)

    report = prepare_single_pass_group(group, force=True, samtools=samtools)
    assert len(report.written) == 1
    assert output_state(target, planned_identities(group)[target.output_alignment])[0] == COMPLETE


def test_forcing_draws_a_complete_output_again(source_files, samtools, tmp_path: Path) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    first = prepare_single_pass_group(group, samtools=samtools).written[0]

    again = prepare_single_pass_group(group, force=True, samtools=samtools).written[0]

    assert again["single_pass_group"]["group_id"] != first["single_pass_group"]["group_id"]


@pytest.mark.parametrize("change", ["touched", "rebuilt", "reference switched"])
def test_a_changed_source_or_reference_is_measured_again_and_its_outputs_refused(
    own_source, samtools, tmp_path: Path, shim_dir: Path, change: str
) -> None:
    output_dir = tmp_path / "out"
    group = _group(own_source, output_dir, targets=(2.0,))
    prepare_single_pass_group(group, samtools=samtools)
    if change == "touched":
        stat = own_source["source"].stat()
        os.utime(own_source["source"], ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))
    elif change == "rebuilt":
        data = own_source["source"].read_bytes()
        own_source["source"].unlink()
        own_source["source"].write_bytes(data)
    else:
        moved = own_source["reference"].with_name("other_reference.fa")
        shutil.copy2(own_source["reference"], moved)
        shutil.copy2(f"{own_source['reference']}.fai", f"{moved}.fai")
        os.utime(moved, ns=(0, own_source["reference"].stat().st_mtime_ns + 10**9))
        group = dataclasses.replace(group, reference_fasta=moved)

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)
    assert raised.value.code == "COVERAGE_OUTPUT_MISMATCH"

    shim, log = _shim(shim_dir, samtools)
    prepare_single_pass_group(group, force=True, samtools=str(shim))
    assert _source_bedcovs(log, own_source["source"]), "the source was not measured again"


def test_the_source_coverage_is_measured_once_per_source_and_bed(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    shim, log = _shim(shim_dir, samtools)
    output_dir = tmp_path / "out"
    prepare_single_pass_group(_group(source_files, output_dir, seed=42), samtools=str(shim))
    prepare_single_pass_group(_group(source_files, output_dir, seed=43), samtools=str(shim))

    measured = _source_bedcovs(log, source_files["source"])
    # Measured in parts (one bedcov per group of contigs), by the first group only.
    assert measured and len(measured) <= 2
    record = json.loads((output_dir / "sampleX.source_coverage.json").read_text())
    assert record["source_alignment"] == str(source_files["source"])
    assert record["regions_bases"] == CALLING_BED_BASES

    # Another calling BED is another measurement, even through the same record.
    other = tmp_path / "other.bed"
    other.write_text("ctgC\t0\t6000\n", encoding="ascii")
    prepare_single_pass_group(
        _group(source_files, tmp_path / "other_out", regions=other,
               record=output_dir / "sampleX.source_coverage.json"),
        samtools=str(shim),
    )
    assert len(_source_bedcovs(log, source_files["source"])) > len(measured)


def test_two_groups_of_one_source_at_once_measure_it_once(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    shim, log = _shim(shim_dir, samtools)
    record = tmp_path / "records" / "sampleX.json"
    errors: list[BaseException] = []

    def draw(seed: int) -> None:
        try:
            prepare_single_pass_group(
                _group(source_files, tmp_path / f"seed{seed}", seed=seed, record=record),
                samtools=str(shim),
            )
        except BaseException as exc:  # noqa: BLE001 -- reported below
            errors.append(exc)

    threads = [threading.Thread(target=draw, args=(seed,)) for seed in (42, 43)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    assert errors == []
    # One measurement: its parts each name a distinct contig group, none twice.
    measured = _source_bedcovs(log, source_files["source"])
    assert 1 <= len(measured) <= 2 and len(set(measured)) == len(measured)


def test_an_output_another_pass_holds_is_refused_and_nothing_is_written(
    source_files, samtools, tmp_path: Path
) -> None:
    import fcntl

    group = _group(source_files, tmp_path / "out", targets=(2.0, 5.0))
    lock = group.targets[1].output_alignment.with_name(
        f".{group.targets[1].output_alignment.name}.lock"
    )
    lock.parent.mkdir(parents=True)
    with lock.open("a") as held:
        fcntl.flock(held.fileno(), fcntl.LOCK_EX)
        with pytest.raises(CoveragePreparationError) as raised:
            prepare_single_pass_group(group, samtools=samtools)

    assert raised.value.code == "COVERAGE_OUTPUT_BUSY"
    assert _leftovers(tmp_path / "out") == []


def test_stale_scratch_and_partials_of_a_killed_pass_are_swept(
    source_files, samtools, tmp_path: Path
) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    (target,) = group.targets
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    stale = output_dir / f".{target.output_alignment.name}.pass.killed"
    stale.mkdir()
    (stale / "header.sam").write_text("@HD\n")
    target.partial(target.output_alignment).write_text("half a cram")

    prepare_single_pass_group(group, samtools=samtools)

    assert _leftovers(output_dir) == sorted(
        [target.output_alignment.name, target.output_index.name, target.metadata_path.name]
    )


# -- refusals and failures --------------------------------------------------------------


def test_a_target_above_the_source_coverage_is_refused_before_anything_is_written(
    source_files, samtools, tmp_path: Path
) -> None:
    output_dir = tmp_path / "out"
    group = _group(source_files, output_dir, targets=(5.0, 10_000.0))

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)

    assert raised.value.code == "TARGET_COVERAGE_UNAVAILABLE"
    assert _leftovers(output_dir) == []


def test_a_failed_writer_ends_the_pass_and_leaves_nothing_that_looks_complete(
    source_files, samtools, tmp_path: Path, shim_dir: Path, monkeypatch
) -> None:
    shim, _ = _shim(shim_dir, samtools)
    output_dir = tmp_path / "out"
    group = _group(source_files, output_dir)
    monkeypatch.setenv("FAIL_OUTPUT_MATCH", "sampleX.5x.seed42")

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=str(shim))

    assert raised.value.code == "COVERAGE_SINGLE_PASS_FAILED"
    assert "injected writer failure" in str(raised.value)
    assert _leftovers(output_dir) == []

    monkeypatch.delenv("FAIL_OUTPUT_MATCH")
    report = prepare_single_pass_group(group, samtools=str(shim))
    assert len(report.written) == 3


def test_an_output_whose_header_is_not_rewritten_is_refused_with_nothing_left(
    source_files, samtools, tmp_path: Path, shim_dir: Path
) -> None:
    """A reheader that changes nothing leaves the source's SO:unsorted: the
    check on every output, before it is committed, refuses it."""
    shim, _ = _shim(shim_dir, samtools, reheader_noop=True)
    output_dir = tmp_path / "out"

    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(_group(source_files, output_dir), samtools=str(shim))

    assert raised.value.code == "COVERAGE_OUTPUT_HEADER_INVALID"
    assert "SO:unsorted" in str(raised.value)
    assert _leftovers(output_dir) == []


@pytest.mark.parametrize("failing", ["index", "record"])
def test_a_failed_commit_leaves_no_final_cram_and_the_next_run_redoes_it(
    source_files, samtools, tmp_path: Path, monkeypatch, failing: str
) -> None:
    group = _group(source_files, tmp_path / "out", targets=(2.0,))
    (target,) = group.targets
    real_replace = os.replace
    final = target.output_index if failing == "index" else target.metadata_path

    def replace(source, destination):
        if Path(destination) == final:
            raise OSError(28, "No space left on device")
        return real_replace(source, destination)

    monkeypatch.setattr(single_pass.os, "replace", replace)
    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)
    assert raised.value.code == "COVERAGE_OUTPUT_UNWRITABLE"
    assert not target.output_alignment.exists()
    assert not target.partial(target.output_alignment).exists()

    monkeypatch.setattr(single_pass.os, "replace", real_replace)
    report = prepare_single_pass_group(group, samtools=samtools)
    assert len(report.written) == 1


def test_an_interruption_stops_the_pass_and_removes_its_partials(
    source_files, samtools, tmp_path: Path, monkeypatch
) -> None:
    output_dir = tmp_path / "out"
    group = _group(source_files, output_dir)

    def interrupted(_descriptor, _chunk):
        raise PassTerminated(15)

    monkeypatch.setattr(single_pass, "_write_all", interrupted)
    with pytest.raises(PassTerminated):
        prepare_single_pass_group(group, samtools=samtools)

    assert _leftovers(output_dir) == []


def test_the_command_line_turns_a_termination_into_its_exit_status(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    def terminated(*_args, **_kwargs):
        raise PassTerminated(15)

    monkeypatch.setattr(single_pass, "prepare_single_pass_group", terminated)

    assert main(_cli_arguments(tmp_path, {"source": tmp_path / "s.bam",
                                          "reference": tmp_path / "r.fa",
                                          "regions": tmp_path / "r.bed"},
                               "--no-slot")) == 143
    assert "signal 15" in capsys.readouterr().err


def test_a_source_without_an_index_is_refused(own_source, samtools, tmp_path: Path) -> None:
    Path(f"{own_source['source']}.bai").unlink()

    with pytest.raises(InputValidationError) as raised:
        prepare_single_pass_group(_group(own_source, tmp_path / "out"), samtools=samtools)

    assert raised.value.code == "COVERAGE_SOURCE_INDEX_MISSING"


def test_a_bed_contig_the_source_does_not_have_is_refused(
    source_files, samtools, tmp_path: Path
) -> None:
    regions = tmp_path / "unknown.bed"
    regions.write_text("ctgA\t0\t100\nctgZ\t0\t100\n", encoding="ascii")
    group = _group(source_files, tmp_path / "out", regions=regions)

    with pytest.raises(InputValidationError) as raised:
        prepare_single_pass_group(group, samtools=samtools)

    assert raised.value.code == "COVERAGE_REGIONS_CONTIG_UNKNOWN"
    assert "ctgZ" in str(raised.value)


def test_measuring_only_writes_the_source_record_and_checks_every_target(
    source_files, samtools, tmp_path: Path
) -> None:
    output_dir = tmp_path / "out"
    report = prepare_single_pass_group(
        _group(source_files, output_dir), measure_only=True, samtools=samtools
    )

    assert report.source_coverage > 10 and report.written == []
    assert _leftovers(output_dir) == []
    assert (output_dir / "sampleX.source_coverage.json").is_file()
    with pytest.raises(CoveragePreparationError) as raised:
        prepare_single_pass_group(
            _group(source_files, output_dir, targets=(5.0, 10_000.0)),
            measure_only=True, samtools=samtools,
        )
    assert raised.value.code == "TARGET_COVERAGE_UNAVAILABLE"


# -- the command line -------------------------------------------------------------------


def _cli_arguments(output_dir: Path, files: dict[str, Path], *extra: str) -> list[str]:
    return [
        "--source-alignment", str(files["source"]),
        "--reference-fasta", str(files["reference"]),
        "--regions-bed", str(files["regions"]),
        "--sample-id", "sampleX",
        "--seed", "44",
        "--output", f"5={output_dir / 'a.cram'}",
        "--output", f"2={output_dir / 'b.cram'}",
        "--source-coverage-record", str(output_dir / "source.json"),
        "--decode-threads", "1",
        "--encode-threads", "1",
        "--memory-gb-per-output", "0.25",
        *extra,
    ]


def test_the_command_line_draws_a_group_holding_a_caller_slot(
    source_files, samtools, tmp_path: Path, monkeypatch, capsys
) -> None:
    import contextlib

    reserved: list[dict] = []

    def acquire(project_root, **request):
        reserved.append({"project_root": Path(project_root), **request})
        return contextlib.nullcontext()

    monkeypatch.setattr("snp_pipeline.caller_slots.acquire_slot", acquire)
    monkeypatch.chdir(tmp_path)
    output_dir = tmp_path / "out"

    assert main(_cli_arguments(output_dir, source_files)) == 0

    printed = capsys.readouterr().out
    assert "WROTE" in printed and str(output_dir / "a.cram") in printed
    for name in ("a", "b"):
        assert (output_dir / f"{name}.cram").is_file()
        assert (output_dir / f"{name}.cram.crai").is_file()
        assert (output_dir / f"{name}.coverage.json").is_file()
    # The process that does the work holds the slot: decoder and two encoders,
    # and a share of memory per output.
    assert [(slot["project_root"], slot["threads"], slot["memory_gb"]) for slot in reserved] == [
        (tmp_path, 3, 0.5)
    ]


def test_the_command_line_reserves_nothing_when_there_is_nothing_to_draw(
    source_files, samtools, tmp_path: Path, monkeypatch
) -> None:
    import contextlib

    reserved: list[dict] = []
    monkeypatch.setattr(
        "snp_pipeline.caller_slots.acquire_slot",
        lambda root, **request: reserved.append(request) or contextlib.nullcontext(),
    )
    output_dir = tmp_path / "out"
    assert main(_cli_arguments(output_dir, source_files, "--no-slot")) == 0
    assert reserved == []

    assert main(_cli_arguments(output_dir, source_files)) == 0
    assert reserved == []


# -- pure logic: no samtools -------------------------------------------------------------


def test_the_header_says_coordinate_order_and_nothing_else_changes() -> None:
    header = (
        "@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:foo\n"
        "@SQ\tSN:ctgA\tLN:10\n"
        "@RG\tID:a\tSM:s\n"
    )
    assert coordinate_sorted_header(header) == (
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:10\n@RG\tID:a\tSM:s\n"
    )
    assert coordinate_sorted_header("@HD\tVN:1.4\n@SQ\tSN:ctgA\tLN:10\n").startswith(
        "@HD\tVN:1.4\tSO:coordinate\n"
    )
    assert coordinate_sorted_header("@SQ\tSN:ctgA\tLN:10\n").splitlines()[0] == (
        f"@HD\tVN:{SAM_SPEC_VERSION}\tSO:coordinate"
    )


def test_the_pass_s_pg_line_follows_the_last_program_and_never_reuses_an_id() -> None:
    header = (
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctgA\tLN:10\n"
        f"@PG\tID:{PG_ID}\tPN:x\n@PG\tID:later\tPN:y\tPP:{PG_ID}\n"
    )
    edited = single_pass_header(header, producer=("samtools", "view", "-s", "42.5", "a b.bam"))

    (pg,) = [line for line in edited.splitlines() if line.startswith(f"@PG\tID:{PG_ID}.")]
    assert pg.split("\t")[1:4] == [f"ID:{PG_ID}.1", "PN:snp_pipeline.coverage_single_pass",
                                   "PP:later"]
    assert pg.endswith("CL:samtools view -s 42.5 'a b.bam'")
    assert "SO:coordinate" in edited.splitlines()[0]
    without = single_pass_header("@SQ\tSN:ctgA\tLN:10\n", producer=("samtools",))
    assert without.splitlines()[-1] == (
        f"@PG\tID:{PG_ID}\tPN:snp_pipeline.coverage_single_pass\tCL:samtools"
    )


def test_header_problems_name_the_order_and_each_sq_without_m5() -> None:
    problems = header_problems(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctgA\tLN:10\tM5:abc\n@SQ\tSN:ctgB\tLN:5\n"
    )
    assert any("SO:unsorted" in problem for problem in problems)
    assert any("ctgB" in problem for problem in problems)
    assert not any("ctgA" in problem for problem in problems)
    assert header_problems("@SQ\tSN:ctgA\tLN:10\tM5:abc\n") == ["no @HD line"]


def test_a_bed_contig_outside_the_header_is_named() -> None:
    check_bed_contigs((BedInterval("ctgA", 0, 1),), ["ctgA", "ctgB"], bed=Path("r.bed"))
    with pytest.raises(InputValidationError) as raised:
        check_bed_contigs(
            (BedInterval("ctgA", 0, 1), BedInterval("ctgQ", 0, 1)), ["ctgA"], bed=Path("r.bed")
        )
    assert raised.value.code == "COVERAGE_REGIONS_CONTIG_UNKNOWN"
    assert raised.value.context["contigs"] == ["ctgQ"]


def test_a_group_reserves_its_decoder_and_every_encoder_and_a_share_per_output() -> None:
    assert group_threads(4, 2, 6) == 16
    resources = GroupResources(decode_threads=4, encode_threads=2, memory_gb_per_output=0.75)
    assert resources.threads(6) == 16 and resources.memory_gb(6) == 4.5


@pytest.mark.parametrize(
    ("values", "code"),
    [
        ((0, 1, 1.0), "RESOURCE_THREADS_INVALID"),
        ((1, True, 1.0), "RESOURCE_THREADS_INVALID"),
        ((1, 1, 0), "RESOURCE_MEMORY_INVALID"),
        ((1, 1, float("nan")), "RESOURCE_MEMORY_INVALID"),
    ],
)
def test_group_resources_are_checked(values, code: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        GroupResources(*values)
    assert raised.value.code == code


@pytest.mark.parametrize(
    ("value", "code"),
    [
        ("5", "COVERAGE_OUTPUT_OPTION_INVALID"),
        ("x=out.cram", "COVERAGE_OUTPUT_OPTION_INVALID"),
        ("-5=out.cram", "TARGET_COVERAGE_INVALID"),
        ("inf=out.cram", "TARGET_COVERAGE_INVALID"),
        ("5=out.bam", "COVERAGE_OUTPUT_FORMAT_INVALID"),
    ],
)
def test_an_output_option_is_target_equals_cram(value: str, code: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        parse_output_option(value)
    assert raised.value.code == code


def test_an_output_option_parses() -> None:
    assert parse_output_option("7.5=d/s.7p5x.seed1.cram") == CoverageTarget(
        7.5, Path("d/s.7p5x.seed1.cram")
    )


def _bare_group(tmp_path: Path, *targets: CoverageTarget, seed: int = 1) -> SinglePassGroup:
    return SinglePassGroup(
        sample_id="s", source_alignment=tmp_path / "s.bam",
        reference_fasta=tmp_path / "r.fa", regions_bed=tmp_path / "r.bed", seed=seed,
        targets=targets, source_coverage_record=tmp_path / "s.json", resources=RESOURCES,
    )


def test_a_group_with_repeated_targets_or_outputs_or_a_bad_seed_is_refused(
    tmp_path: Path,
) -> None:
    cases = [
        ((CoverageTarget(5, tmp_path / "a.cram"), CoverageTarget(5, tmp_path / "b.cram")), 1,
         "COVERAGE_TARGET_REPEATED"),
        ((CoverageTarget(5, tmp_path / "a.cram"), CoverageTarget(6, tmp_path / "a.cram")), 1,
         "COVERAGE_OUTPUT_REPEATED"),
        ((), 1, "TARGET_COVERAGE_MISSING"),
        ((CoverageTarget(5, tmp_path / "a.cram"),), 2**31, "DOWNSAMPLING_SEED_INVALID"),
    ]
    for targets, seed, code in cases:
        with pytest.raises(InputValidationError) as raised:
            _bare_group(tmp_path, *targets, seed=seed)
        assert raised.value.code == code


def test_the_plan_identity_names_inputs_by_content_and_stat_never_by_path() -> None:
    identity = plan_identity(
        sample_id="s", seed=3, target_coverage=5.0, regions_sha256="abc",
        source=FileIdentity(10, 20), reference=FileIdentity(30, 40),
    )
    assert tuple(identity) == PLAN_FIELDS
    assert identity == {
        "schema_version": SIDECAR_SCHEMA_VERSION,
        "sample_id": "s",
        "read_selection": "regions_bed",
        "regions_bed_sha256": "abc",
        "source_size_bytes": 10,
        "source_mtime_ns": 20,
        "reference_size_bytes": 30,
        "reference_mtime_ns": 40,
        "downsampling_seed": 3,
        "target_coverage": 5.0,
    }
    assert not any("path" in name or name.endswith(("_alignment", "_fasta")) for name in identity)


def test_the_source_key_takes_size_and_mtime_as_given() -> None:
    assert source_key(
        source=FileIdentity(1, 2), reference=FileIdentity(3, 4), regions_sha256="r",
        samtools_version="9.9",
    ) == {
        "source_size_bytes": 1, "source_mtime_ns": 2, "reference_size_bytes": 3,
        "reference_mtime_ns": 4, "regions_bed_sha256": "r", "samtools": "9.9",
    }


def test_the_output_record_schema_is_built_without_samtools(tmp_path: Path) -> None:
    targets = (CoverageTarget(2.0, tmp_path / "a.cram"), CoverageTarget(5.0, tmp_path / "b.cram"))
    group = _bare_group(tmp_path, *targets)
    identity = plan_identity(
        sample_id="s", seed=1, target_coverage=2.0, regions_sha256="sha",
        source=FileIdentity(100, 200), reference=FileIdentity(300, 400),
    )
    commands = PassCommands(
        producer=("samtools", "view", "producer"),
        reheader=("samtools", "reheader", "-P", "/scratch/header.sam", "-"),
        writers=(("w1",), ("w2",)),
        prefilter_argument="1.500000000000",
    )

    record = output_record(
        group=group, target=targets[0], identity=identity, fraction=0.2,
        source=CoverageMeasurement(regions_bases=1000, depth_sum=10_000),
        source_measured_utc="then",
        achieved=CoverageMeasurement(regions_bases=1000, depth_sum=2_100),
        achieved_commands=[("bedcov", "x")], header="@HD\tVN:1.6\n@SQ\tSN:ctgA\tM5:x\n",
        group_id="g", group_targets=targets, commands=commands, writer=("w1",),
        measurement_workers=3, versions={"samtools": "1", "htslib": "1"},
        output_size_bytes=77, started_utc="a", finished_utc="b",
    )

    assert {name: record[name] for name in PLAN_FIELDS} == identity
    assert record["regions_bases"] == 1000
    assert record["source_coverage"] == 10.0 and record["achieved_coverage"] == 2.1
    assert record["achieved_depth_sum"] == 2_100 and record["source_depth_sum"] == 10_000
    assert record["samtools_subsample_argument"] == "1.200000000000"
    assert record["output_size_bytes"] == 77 and "output_cram" not in record
    assert record["single_pass_group"]["outputs"] == [
        {"target_coverage": 2.0, "output_alignment": str(tmp_path / "a.cram")},
        {"target_coverage": 5.0, "output_alignment": str(tmp_path / "b.cram")},
    ]
    assert record["resources"]["threads"] == 3 and record["resources"]["memory_gb"] == 1.0
    assert "/scratch/header.sam" not in json.dumps(record)
    assert record["header"]["sq_lines"] == record["header"]["sq_lines_with_m5"] == 1


def test_the_tools_switch_turns_a_missing_samtools_into_a_failure(monkeypatch) -> None:
    monkeypatch.setenv("PATH", "")
    monkeypatch.delenv(REQUIRE_TOOLS_ENV, raising=False)
    with pytest.raises(pytest.skip.Exception):
        required_tool("samtools")
    monkeypatch.setenv(REQUIRE_TOOLS_ENV, "1")
    with pytest.raises(pytest.fail.Exception):
        required_tool("samtools")


def test_samtools_versions_reads_a_version_text_that_is_not_utf8(tmp_path: Path) -> None:
    """A distribution's samtools prints its build flags, which may hold Latin-1
    guillemets (Debian's ``-ffile-prefix-map=\\xabBUILDPATH\\xbb=.``): the
    version is still read, rather than the pass failing on the decode."""
    fake = tmp_path / "samtools"
    fake.write_bytes(
        b"#!/bin/sh\nprintf 'samtools 1.21\\nUsing htslib 1.21\\n"
        b"CFLAGS: -ffile-prefix-map=\\253BUILDPATH\\273=.\\n'\n"
    )
    fake.chmod(0o755)

    assert single_pass.samtools_versions(str(fake)) == {"samtools": "1.21", "htslib": "1.21"}


def test_a_source_header_that_is_not_utf8_is_written_byte_for_byte(
    source_files, samtools, tmp_path: Path
) -> None:
    """A Latin-1 @CO line in the source's header reaches every output unchanged."""
    comment = b"@CO\tcaf\xe9 \xabsample\xbb"
    sam = source_files["source"].with_suffix(".sam").read_bytes().split(b"\n")
    sam.insert(1, comment)
    latin_sam = tmp_path / "latin.sam"
    latin_sam.write_bytes(b"\n".join(sam))
    latin = tmp_path / "latin.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(latin), str(latin_sam)], check=True)
    subprocess.run([samtools, "index", str(latin)], check=True)
    group = _group({**source_files, "source": latin}, tmp_path / "out", targets=(2.0,))

    prepare_single_pass_group(group, samtools=samtools)

    (target,) = group.targets
    written = subprocess.run(
        [samtools, "view", "-H", "--no-PG", str(target.output_alignment)],
        check=True, capture_output=True,
    ).stdout
    assert comment in written.split(b"\n")
