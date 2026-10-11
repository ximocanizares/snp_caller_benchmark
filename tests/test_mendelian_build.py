"""The Mendelian builder's command line (`mendelian_build`): where its scratch
goes and how much it needs, how its outputs are published, what a second
build of the same outputs and a killed one leave, the skip of fresh outputs,
and every argument checked before an input is read."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from conftest import required_tool
from snp_pipeline.benchmark import mendelian_build, mendelian_stream
from snp_pipeline.benchmark.mendelian_build import main
from snp_pipeline.errors import ComparisonError
from snp_pipeline.tables_io import file_lock

ROLES = ("child", "father", "mother")


def _header(sample: str) -> str:
    return (
        "##fileformat=VCFv4.2\n##contig=<ID=ctgA,length=5000>\n##contig=<ID=ctgB,length=5000>\n"
        '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    )


def _trio(root: Path) -> Path:
    for tool in ("bcftools", "bgzip", "tabix"):
        required_tool(tool)
    genotypes = {"child": ("0/1", "1/1", "0/1"), "father": ("0/1", "0/1", "0/0"),
                 "mother": ("0/0", "0/1", "0/0")}
    for kind in ("caller", "truth"):
        for role in ROLES:
            lines = [_header(f"sample{role[0].upper()}")]
            for contig in ("ctgA", "ctgB"):
                for index, pos in enumerate(range(100, 4000, 37)):
                    genotype = genotypes[role][index % 3]
                    if genotype == "0/0":
                        continue
                    filter_value = "LowQual" if index % 7 == 0 else "PASS"
                    lines.append(
                        f"{contig}\t{pos}\t.\tA\tC\t{(index * 13) % 97}.5\t{filter_value}\t.\t"
                        f"GT:GQ\t{genotype}:{index % 60}\n"
                    )
            plain = root / "in" / kind / f"{role}.vcf"
            plain.parent.mkdir(parents=True, exist_ok=True)
            plain.write_text("".join(lines), encoding="utf-8")
            subprocess.run(["bgzip", "-f", str(plain)], check=True)
            subprocess.run(["tabix", "-f", "-p", "vcf", f"{plain}.gz"], check=True)
    (root / "in" / "regions.bed").write_text("ctgA\t0\t5000\nctgB\t0\t3000\n", encoding="utf-8")
    return root


OUTPUTS = {
    "--output": "mendelian.tsv",
    "--violations-output": "mendelian.violations.tsv",
    "--gq-output": "mendelian.gq.tsv",
    "--genotype-patterns-output": "mendelian.genotype_patterns.tsv",
    "--qual-sweep-output": "mendelian.qual_sweep.tsv",
    "--testability-qual-sweep-output": "mendelian.testability_qual_sweep.tsv",
    "--denovo-review-output": "mendelian.denovo_review.tsv",
    "--variant-quality-output": "variant_quality.parquet",
}


def _arguments(out: str = "out", *extra: str) -> list[str]:
    arguments = [
        "--child-vcf", "in/caller/child.vcf.gz",
        "--father-vcf", "in/caller/father.vcf.gz",
        "--mother-vcf", "in/caller/mother.vcf.gz",
        "--child-sample-id", "sampleC", "--father-sample-id", "sampleF",
        "--mother-sample-id", "sampleM",
        "--truth-child-vcf", "in/truth/child.vcf.gz",
        "--truth-father-vcf", "in/truth/father.vcf.gz",
        "--truth-mother-vcf", "in/truth/mother.vcf.gz",
        "--regions-bed", "in/regions.bed",
        "--caller", "toy", "--run-id", "r1", "--coverage", "30",
    ]
    for option, name in OUTPUTS.items():
        arguments += [option, f"{out}/{name}"]
    return [*arguments, *extra]


def _contents(directory: Path) -> dict[str, tuple[bytes, int]]:
    return {
        path.name: (path.read_bytes(), path.stat().st_mtime_ns)
        for path in sorted(directory.iterdir())
        if path.is_file() and not path.name.startswith(".")
    }


@pytest.fixture()
def trio(tmp_path: Path, monkeypatch) -> Path:
    _trio(tmp_path)
    monkeypatch.chdir(tmp_path)
    return tmp_path


# -- scratch ------------------------------------------------------------------------------


def test_the_scratch_is_beside_the_outputs_and_gone_after(trio: Path, monkeypatch) -> None:
    """The merged trios and the spools go to a hidden directory beside
    ``--output``, never under TMPDIR, and are removed when the build ends."""
    elsewhere = trio / "tmpdir"
    elsewhere.mkdir()
    monkeypatch.setenv("TMPDIR", str(elsewhere))
    monkeypatch.setattr(tempfile, "tempdir", None)
    seen: list[Path] = []
    real = mendelian_stream.count_trio

    def spying(build, *, scratch, write_violations=None):
        seen.append(scratch)
        tables = real(build, scratch=scratch, write_violations=write_violations)
        # The merged BCFs and the sweep spool are gone once the counts are.
        assert not list(scratch.rglob("*.bcf")) and not (scratch / "sweep.tsv.gz").exists()
        return tables

    monkeypatch.setattr(mendelian_build, "count_trio", spying)
    assert main(_arguments()) == 0
    (scratch,) = seen
    assert scratch.parent == trio / "out"
    assert scratch.name.startswith(".mendelian.tsv.scratch-")
    assert not scratch.exists()
    assert list(elsewhere.iterdir()) == []
    assert sorted(path.name for path in (trio / "out").iterdir() if path.name.startswith(".")) == [
        ".mendelian.tsv.lock"
    ]


def test_an_explicit_scratch_directory_is_used_and_emptied(trio: Path, monkeypatch) -> None:
    seen: list[Path] = []
    real = mendelian_stream.count_trio

    def spying(build, *, scratch, write_violations=None):
        seen.append(scratch)
        return real(build, scratch=scratch, write_violations=write_violations)

    monkeypatch.setattr(mendelian_build, "count_trio", spying)
    assert main(_arguments("out", "--scratch-dir", "scratch")) == 0
    assert seen[0].parent == trio / "scratch"
    assert list((trio / "scratch").iterdir()) == []


def test_too_little_space_for_the_scratch_is_refused_before_the_merge(
    trio: Path, monkeypatch
) -> None:
    merges: list[object] = []
    monkeypatch.setattr(mendelian_stream, "merge_trio", lambda *a, **k: merges.append(a))
    real = shutil.disk_usage

    def tight(path):
        usage = real(path)
        return usage._replace(free=1_000)

    monkeypatch.setattr(shutil, "disk_usage", tight)
    with pytest.raises(ComparisonError) as raised:
        main(_arguments())
    assert raised.value.code == "MENDELIAN_SCRATCH_SPACE"
    assert merges == []
    assert raised.value.context["needed_bytes"] > 1_000
    assert [path.name for path in (trio / "out").iterdir()] == [".mendelian.tsv.lock"]


def test_the_space_estimate_grows_with_what_is_asked_for(trio: Path) -> None:
    def estimate(*extra: str) -> mendelian_build.SpaceEstimate:
        arguments = [
            "--child-vcf", "in/caller/child.vcf.gz",
            "--father-vcf", "in/caller/father.vcf.gz",
            "--mother-vcf", "in/caller/mother.vcf.gz",
            "--regions-bed", "in/regions.bed", "--output", "out/m.tsv",
            "--caller", "toy", "--run-id", "r1", "--coverage", "30", *extra,
        ]
        args = mendelian_build.build_parser().parse_args(arguments)
        request = mendelian_build.request_from_arguments(args, arguments)
        return mendelian_build.space_estimate(request.build)

    counts = estimate()
    swept = estimate("--qual-sweep-output", "out/s.tsv")
    with_parquet = estimate("--variant-quality-output", "out/v.parquet")
    inputs = sum((trio / "in" / "caller" / f"{role}.vcf.gz").stat().st_size for role in ROLES)
    assert counts.scratch == int(mendelian_build.MERGED_BCF_PER_INPUT_BYTE * inputs)
    assert swept.scratch > counts.scratch
    assert with_parquet.outputs > counts.outputs


def test_stale_scratch_is_swept_and_a_siblings_is_not(trio: Path) -> None:
    """What a killed build left beside the outputs -- a scratch directory, a
    staged output -- is removed under the lock; the scratch of a sibling
    output named like one of these plus a suffix is not."""
    out = trio / "out"
    out.mkdir()
    (out / ".mendelian.tsv.scratch-dead1234").mkdir()
    (out / ".mendelian.tsv.scratch-dead1234" / "caller").mkdir()
    (out / ".mendelian.tsv.ab12cd34").write_text("a staged table")
    (out / ".mendelian.violations.tsv.zz99yy88").write_text("a staged violations table")
    (out / ".variant_quality.parquet.q1w2e3r4").write_text("a staged Parquet")
    (out / ".mendelian.tsv.gz.ab12cd34").write_text("a sibling's partial")
    (out / "mendelian.tsv.gz").write_text("a sibling")
    assert main(_arguments()) == 0
    hidden = sorted(path.name for path in out.iterdir() if path.name.startswith("."))
    assert hidden == [".mendelian.tsv.gz.ab12cd34", ".mendelian.tsv.lock"]
    assert (out / "mendelian.tsv.gz").read_text() == "a sibling"


def test_a_second_build_of_the_same_outputs_is_refused(trio: Path) -> None:
    lock = trio / "out" / ".mendelian.tsv.lock"
    with file_lock(lock, error=ComparisonError, code="X", holder="the test"):
        with pytest.raises(ComparisonError) as raised:
            main(_arguments())
    assert raised.value.code == "MENDELIAN_OUTPUT_BUSY"
    assert [path.name for path in (trio / "out").iterdir()] == [".mendelian.tsv.lock"]


# -- publishing ---------------------------------------------------------------------------


@pytest.mark.parametrize("failing", ["the Parquet", "the de novo table", "publishing"])
def test_a_build_that_fails_late_leaves_every_previous_output(
    trio: Path, monkeypatch, failing: str
) -> None:
    """Every output is staged beside its target and published only once the
    whole build has succeeded: a failure after the counts, while the last
    output is written or while they are published, leaves each previous output
    byte for byte and untouched, and no staged file or scratch."""
    assert main(_arguments()) == 0
    before = _contents(trio / "out")
    assert len(before) == len(OUTPUTS) + 3  # and the three sidecars
    if failing == "the Parquet":

        def broken(*args, **kwargs):
            raise OSError("the disk went away")

        monkeypatch.setattr(mendelian_build, "write_ordered_variant_quality_parquet", broken)
    elif failing == "the de novo table":
        real = mendelian_build.write_tables

        def broken(request, tables, staged):
            real(request, tables, staged)
            raise OSError("the disk went away")

        monkeypatch.setattr(mendelian_build, "write_tables", broken)
    else:
        real_replace = os.replace
        calls: list[object] = []

        def broken(source, target):
            calls.append(target)
            if len(calls) == 1:
                raise OSError("the rename failed")
            return real_replace(source, target)

        monkeypatch.setattr(os, "replace", broken)
    with pytest.raises(OSError):
        main(_arguments("out", "--coverage", "31"))
    monkeypatch.undo()
    assert _contents(trio / "out") == before
    assert sorted(path.name for path in (trio / "out").iterdir() if path.name.startswith(".")) == [
        ".mendelian.tsv.lock"
    ]


def test_published_outputs_have_the_mode_a_plain_write_gives(trio: Path) -> None:
    assert main(_arguments()) == 0
    umask = os.umask(0)
    os.umask(umask)
    for path in (trio / "out").iterdir():
        if not path.name.startswith("."):
            assert path.stat().st_mode & 0o777 == 0o666 & ~umask, path.name


def test_two_outputs_on_one_path_are_refused_before_any_read(trio: Path, monkeypatch) -> None:
    merges: list[object] = []
    monkeypatch.setattr(mendelian_stream, "merge_trio", lambda *a, **k: merges.append(a))
    arguments = _arguments()
    # A table named like another table's sidecar would overwrite it.
    arguments[arguments.index("--gq-output") + 1] = "out/mendelian.qual_sweep.metadata.json"
    with pytest.raises(ComparisonError) as raised:
        main(arguments)
    assert raised.value.code == "MENDELIAN_OUTPUT_PATHS_COLLIDE"
    assert merges == []


# -- fresh outputs ------------------------------------------------------------------------


def test_skip_fresh_skips_a_build_whose_manifest_matches_and_rebuilds_on_a_change(
    trio: Path, capsys
) -> None:
    arguments = _arguments("out", "--skip-fresh")
    assert main(arguments) == 0
    manifest = trio / "out" / "mendelian.tsv.metadata.json"
    assert manifest.exists()
    first = _contents(trio / "out")
    capsys.readouterr()
    assert main(arguments) == 0
    assert capsys.readouterr().out.startswith("FRESH ")
    assert _contents(trio / "out") == first
    # An input that changes makes the outputs stale.
    vcf = trio / "in" / "truth" / "mother.vcf.gz"
    os.utime(vcf, ns=(vcf.stat().st_atime_ns, vcf.stat().st_mtime_ns + 1_000_000_000))
    assert main(arguments) == 0
    assert "FRESH" not in capsys.readouterr().out
    assert _contents(trio / "out")["mendelian.tsv"][1] != first["mendelian.tsv"][1]
    # An output that changes does too.
    (trio / "out" / "mendelian.gq.tsv").write_text("edited\n")
    assert main(arguments) == 0
    assert "FRESH" not in capsys.readouterr().out
    assert (trio / "out" / "mendelian.gq.tsv").read_text() != "edited\n"


def test_without_skip_fresh_no_manifest_is_written_and_an_old_one_is_removed(
    trio: Path,
) -> None:
    assert main(_arguments("out", "--skip-fresh")) == 0
    assert (trio / "out" / "mendelian.tsv.metadata.json").exists()
    assert main(_arguments()) == 0
    assert not (trio / "out" / "mendelian.tsv.metadata.json").exists()


def test_a_failed_build_leaves_no_manifest_that_calls_the_old_outputs_fresh(
    trio: Path, monkeypatch
) -> None:
    assert main(_arguments("out", "--skip-fresh")) == 0

    def broken(*args, **kwargs):
        raise OSError("the disk went away")

    monkeypatch.setattr(mendelian_build, "write_ordered_variant_quality_parquet", broken)
    with pytest.raises(OSError):
        main(_arguments("out", "--skip-fresh", "--coverage", "31"))
    assert not (trio / "out" / "mendelian.tsv.metadata.json").exists()


# -- arguments ----------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("change", "code", "message"),
    [
        (("--gq-threshold", "-1"), "MENDELIAN_GQ_THRESHOLD_INVALID", "non-negative"),
        (("--qual-sweep-points", "1"), "MENDELIAN_QUAL_SWEEP_POINTS_INVALID", "two grid points"),
        (("--coverage", "0"), "MENDELIAN_ARGUMENT_INVALID", "Coverage"),
        (("--coverage", "nan"), "MENDELIAN_ARGUMENT_INVALID", "Coverage"),
        (("--replicate", "0"), "MENDELIAN_ARGUMENT_INVALID", "Replicate"),
        (("--caller", " "), "MENDELIAN_ARGUMENT_INVALID", "caller"),
    ],
)
def test_an_argument_is_refused_before_any_input_is_read(
    trio: Path, monkeypatch, change: tuple[str, str], code: str, message: str
) -> None:
    """Refused by the tables once the whole trio had been read, before;
    refused before the merge now, with the same words."""
    touched: list[object] = []
    monkeypatch.setattr(mendelian_stream, "merge_trio", lambda *a, **k: touched.append(a))
    monkeypatch.setattr(mendelian_build, "make_scratch", lambda *a: touched.append(a))
    with pytest.raises(ComparisonError) as raised:
        main(_arguments("out", *change))
    assert raised.value.code == code
    assert message in str(raised.value)
    assert touched == []
    assert not (trio / "out").exists()
