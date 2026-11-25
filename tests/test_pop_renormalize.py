"""Re-normalizing a population caller run from its raw VCF, without running the caller.

A caller run's manifest describes two things: the caller run and the canonical
normalization of its output. When only the normalization changes, the honest
update rewrites the second and leaves the first as the run left it. These tests
hold the command to that, for a manifest shaped like each of the four callers'.
"""

from __future__ import annotations

import fcntl
import gzip
import json
import shutil
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import (
    fingerprint_sidecar_path,
    load_dependency_fingerprint,
    load_population_config,
    write_fingerprinted_json_artifact,
)

needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None or shutil.which("tabix") is None,
    reason="bcftools and tabix are not installed",
)

_SAMPLES = ("S1", "S2", "S3")
_CONTIG = "chr1"
_SEQUENCE = "TTTTT" + "CA" + "T" * 12 + "A" + "T" * 20
# CA>G leaves bcftools' atom state behind; the triallelic SNP after it inherits
# it when the two are atomized as one stream, which is how the fixture's stale
# normalized VCF is made.
_RAW_ROWS = (
    f"{_CONTIG}\t6\t.\tCA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
    f"{_CONTIG}\t20\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/1\t0/2\t1/2\n"
)
_TOOLKIT = {"commit": "0123456789abcdef0123456789abcdef01234567", "tree_dirty": False}

# The keys each caller's run manifest carries, as the four runners write them;
# their values do not matter here, only that every one of them survives.
_SHAPES = {
    "freebayes": {
        "schema_version": "ibs-freebayes-population-run-v1",
        "caller_engine": "freebayes",
        "mode": "population_multisample_partitioned",
        "caller_args": [],
        "partitioning": {"required": True, "strategy": "chromosome_from_bed", "partition_count": 1},
        "partitions": [{"partition_id": "0001_chr1", "chrom": "chr1", "runtime_seconds": 1.5}],
        "execution_budget": {"jobs": 2, "threads_per_job": 1},
    },
    "gatk_combinegvcfs_by_chrom": {
        "schema_version": "ibs-gatk-population-run-v1",
        "caller_engine": "gatk",
        "mode": "haplotypecaller_gvcf_combinegvcfs_genotypegvcfs_partitioned",
        "joint_calling_method": "combine_gvcfs",
        "haplotypecaller_args": [],
        "partitioning": {"required": True, "strategy": "chromosome_from_bed", "partition_count": 1},
        "partitions": [{"partition_id": "0001_chr1", "chrom": "chr1"}],
        "execution_budget": {"jobs": 2},
    },
    "deepvariant_glnexus": {
        "schema_version": "ibs-deepvariant-glnexus-population-run-v1",
        "caller_engine": "deepvariant_glnexus",
        "mode": "deepvariant_gvcf_glnexus_partitioned",
        "model_type": "WGS",
        "glnexus_config": "DeepVariant",
        "deepvariant_args": [],
        "partitioning": {"required": True, "strategy": "single_bed", "partition_count": 1},
        "partitions": [{"partition_id": "0001_all"}],
        "execution_budget": {"jobs": 1},
    },
    "join_per_sample": {
        "schema_version": "ibs-join-per-sample-population-run-v3",
        "caller_engine": "join_per_sample",
        "mode": "population_psp_cohort",
        "engine": "pop_var_caller",
        "caller_version": "25bfe313724d2c0d00608c4376977a1100a8cf5d",
        "caller_tree_dirty": False,
        "caller_checkout": "/opt/join_per_sample_vcfs",
        "container_image": "localhost/snp-pipeline:py3.13.12",
        "container_image_id": "e18c8d013c74",
        "container_image_digest": "sha256:0e49",
        "psp_args": [],
        "fit_args": [],
        "call_args": [],
        "psp_parallelism": {"enabled": True, "jobs": 2},
        "parameter_source": "defaults",
        "threads": 1,
        "stages": [{"stage": "pileup", "sample_id": "S1"}],
    },
}


def _write_study(tmp_path: Path) -> Path:
    """A study root with a config, a reference and the files the samples name."""
    (tmp_path / "config").mkdir()
    reference = tmp_path / "ref.fa"
    reference.write_text(f">{_CONTIG}\n{_SEQUENCE}\n", encoding="ascii")
    offset = len(_CONTIG) + 2
    (tmp_path / "ref.fa.fai").write_text(
        f"{_CONTIG}\t{len(_SEQUENCE)}\t{offset}\t{len(_SEQUENCE)}\t{len(_SEQUENCE) + 1}\n",
        encoding="ascii",
    )
    (tmp_path / "regions.bed").write_text(f"{_CONTIG}\t0\t{len(_SEQUENCE)}\n", encoding="ascii")
    rows = []
    for sample_id in _SAMPLES:
        files = [tmp_path / f"{sample_id}.{suffix}" for suffix in ("bam", "bam.bai", "vcf", "vcf.tbi")]
        for path in files:
            path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t" + "\t".join(str(path) for path in files) + "\n")
    (tmp_path / "samples.tsv").write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n" + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "config" / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "reference:\n"
        f"  fasta: {reference}\n"
        f"  fai: {tmp_path / 'ref.fa.fai'}\n"
        "regions:\n"
        f"  bed: {tmp_path / 'regions.bed'}\n"
        "inputs:\n"
        f"  sample_table: {tmp_path / 'samples.tsv'}\n"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n",
        encoding="utf-8",
    )
    return config


def _bgzip_vcf(path: Path, rows: str, samples: tuple[str, ...] = _SAMPLES) -> None:
    plain = path.with_name(path.name + ".plain.vcf")
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={_CONTIG},length={len(_SEQUENCE)}>\n"
        '##FILTER=<ID=MONOALLELIC,Description="One ALT GLnexus could not merge">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
        + rows,
        encoding="ascii",
    )
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True, capture_output=True)
    subprocess.run(["bcftools", "index", "--force", "--tbi", str(path)], check=True, capture_output=True)
    plain.unlink()


def _stale_normalized(raw: Path, output: Path, reference: Path) -> None:
    """What the canonical normalization wrote before it isolated records: one stream."""
    atomized = output.with_name("stale.atomized.bcf")
    subprocess.run(
        ["bcftools", "norm", "--no-version", "-f", str(reference), "-a", "--atom-overlaps", "*",
         "-Ou", "-o", str(atomized), str(raw)],
        check=True,
        capture_output=True,
    )
    subprocess.run(
        ["bcftools", "norm", "--no-version", "-f", str(reference), "-m", "-any", "-Oz",
         "-o", str(output), str(atomized)],
        check=True,
        capture_output=True,
    )
    subprocess.run(["bcftools", "index", "--force", "--tbi", str(output)], check=True, capture_output=True)
    atomized.unlink()


_OLD_NORMALIZATION = {
    "tool": "bcftools",
    "commands": [["bcftools", "norm", "--no-version", "-a", "--atom-overlaps", "*"]],
    "skipped": False,
    "dry_run": False,
    "runtime_seconds": 1.25,
    "split_multiallelics": True,
    "left_aligned": True,
    "atomized": True,
    "atom_overlaps": "*",
}


def _write_caller_run(
    config_path: Path,
    caller: str,
    *,
    dry_run: bool = False,
    manifest_caller: str | None = None,
    raw_rows: str = _RAW_ROWS,
    raw_samples: tuple[str, ...] = _SAMPLES,
) -> Path:
    """A finished caller run: raw output, the stream-normalized VCF, manifest, sidecar."""
    root = config_path.parent.parent
    run_dir = root / "results" / "ibs_population_benchmark" / "callers" / caller
    run_dir.mkdir(parents=True)
    raw = run_dir / "raw.vcf.gz"
    normalized = run_dir / "normalized.vcf.gz"
    _bgzip_vcf(raw, raw_rows, raw_samples)
    _stale_normalized(raw, normalized, root / "ref.fa")
    extra_input = run_dir / "inputs" / "bams.list"
    extra_input.parent.mkdir()
    extra_input.write_text("S1.bam\n", encoding="ascii")
    relative = f"results/ibs_population_benchmark/callers/{caller}"
    payload = {
        "created_time_utc": "2026-09-26T06:48:29Z",
        "benchmark_id": "test_ibs",
        "caller": manifest_caller or caller,
        "dry_run": dry_run,
        "reference_fasta": str(root / "ref.fa"),
        "regions_bed": str(root / "regions.bed"),
        "sample_table": str(root / "samples.tsv"),
        "sample_count": len(_SAMPLES),
        "samples": list(_SAMPLES),
        "telemetry_sampling_interval_seconds": 1,
        "outputs": {
            "raw_vcf": f"{relative}/raw.vcf.gz",
            "raw_vcf_index": f"{relative}/raw.vcf.gz.tbi",
            "normalized_vcf": f"{relative}/normalized.vcf.gz",
            "normalized_vcf_index": f"{relative}/normalized.vcf.gz.tbi",
        },
        "normalization": dict(_OLD_NORMALIZATION),
        "resources": {"wall_seconds": 12.5, "max_rss_mb": 100.0},
        **_SHAPES[caller],
    }
    write_fingerprinted_json_artifact(
        run_dir / "run_manifest.json",
        payload,
        artifact_type="caller_run_manifest",
        input_paths=(
            config_path,
            root / "samples.tsv",
            root / "ref.fa",
            root / "ref.fa.fai",
            root / "regions.bed",
            extra_input,
            raw,
            Path(f"{raw}.tbi"),
            normalized,
            Path(f"{normalized}.tbi"),
        ),
        parameters={"caller": caller, "mode": payload["mode"], "dry_run": dry_run},
        project_root=root,
    )
    return run_dir


def _records(path: Path) -> list[tuple[int, str, str, tuple[str, ...]]]:
    rows = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            rows.append((int(fields[1]), fields[3], fields[4], tuple(fields[9:])))
    return rows


def _renormalize(config_path: Path, caller: str, **kwargs):
    from snp_pipeline.pop_renormalize import renormalize_pop_caller_run

    config = load_population_config(config_path, project_root=config_path.parent.parent)
    with patch("snp_pipeline.pop_renormalize.toolkit_checkout", return_value=dict(_TOOLKIT)):
        return renormalize_pop_caller_run(config, caller=caller, **kwargs)


@needs_bcftools
@pytest.mark.parametrize("caller", sorted(_SHAPES))
def test_only_the_normalization_of_a_caller_run_is_replaced(tmp_path: Path, caller: str) -> None:
    """The caller's sections stay as the run left them; the normalization is new and says so."""
    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, caller)
    manifest_path = run_dir / "run_manifest.json"
    before = json.loads(manifest_path.read_text(encoding="utf-8"))
    sidecar_before = load_dependency_fingerprint(
        fingerprint_sidecar_path(manifest_path), project_root=tmp_path
    )
    stale = _records(run_dir / "normalized.vcf.gz")

    result = _renormalize(config_path, caller)

    after = json.loads(manifest_path.read_text(encoding="utf-8"))
    # Everything but the normalization is the caller run's, untouched.
    untouched = set(before) - {"normalization"}
    assert {key: after[key] for key in untouched} == {key: before[key] for key in untouched}
    assert set(after) == set(before) | {"superseded_normalizations"}

    # The previous normalization is kept, with when it was replaced and the
    # toolkit commit that produced it -- which a run before this command did not
    # record, and the entry says so rather than guessing.
    (superseded,) = after["superseded_normalizations"]
    assert superseded["normalization"] == before["normalization"]
    assert superseded["superseded_time_utc"]
    assert superseded["normalized_time_utc"] == before["created_time_utc"]
    assert superseded["toolkit_commit"] is None
    assert superseded["toolkit_commit_source"] == "not recorded by the run that wrote it"

    # The new block is the canonical normalization's, with what produced it.
    block = after["normalization"]
    assert block["atomize_isolation"] == "ibs-atomize-isolation-v1"
    assert block["source_record_tags"] == ["IBS_REALIGNED_FROM", "IBS_ATOMIZED_FROM"]
    assert block["toolkit_commit"] == _TOOLKIT["commit"]
    assert block["toolkit_tree_dirty"] is False
    assert block["bcftools_version"].startswith("1.")
    assert block["htslib_version"].startswith("1.")
    assert block["normalized_time_utc"] == superseded["superseded_time_utc"]
    assert block["skipped"] is False
    assert result.manifest_path == manifest_path

    # The VCF the manifest names is the new one: the SNP's genotypes as it gives
    # them alone, where the stale one had them from the record before it.
    renormalized = _records(run_dir / "normalized.vcf.gz")
    snp = {(ref, alt): gts for pos, ref, alt, gts in renormalized if pos == 20 and alt != "*"}
    assert snp[("A", "G")] == ("0/1", "0/0", "1/0")
    assert snp[("A", "T")] == ("0/0", "0/1", "0/1")
    assert renormalized != stale

    # The manifest is fingerprinted again over the inputs its sidecar recorded.
    sidecar_after = load_dependency_fingerprint(
        fingerprint_sidecar_path(manifest_path), project_root=tmp_path
    )
    assert sidecar_before is not None and sidecar_after is not None
    assert [entry["path"] for entry in sidecar_after.payload["inputs"]] == [
        entry["path"] for entry in sidecar_before.payload["inputs"]
    ]
    assert sidecar_after.payload["outputs"] == sidecar_before.payload["outputs"]
    assert sidecar_after.payload["command"] == sidecar_before.payload["command"]
    kept = {"content_sha256"}
    assert {k: v for k, v in sidecar_after.payload["parameters"].items() if k not in kept} == {
        k: v for k, v in sidecar_before.payload["parameters"].items() if k not in kept
    }
    assert sidecar_after.fingerprint != sidecar_before.fingerprint


@needs_bcftools
def test_a_second_renormalization_keeps_both_with_the_commit_of_each(tmp_path: Path) -> None:
    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    first = _renormalize(config_path, "freebayes")
    first_block = json.loads(first.manifest_path.read_text(encoding="utf-8"))["normalization"]

    _renormalize(config_path, "freebayes")

    after = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert [entry["toolkit_commit"] for entry in after["superseded_normalizations"]] == [
        None,
        _TOOLKIT["commit"],
    ]
    assert after["superseded_normalizations"][1]["toolkit_commit_source"] == "recorded"
    assert after["superseded_normalizations"][1]["normalization"] == first_block
    assert (
        after["superseded_normalizations"][1]["normalized_time_utc"]
        == first_block["normalized_time_utc"]
    )


def _refusal(tmp_path: Path, caller: str, *, setup) -> tuple[InputValidationError, dict[str, bytes]]:
    config_path = _write_study(tmp_path)
    run_dir = setup(config_path)
    files_before = {
        str(path): path.read_bytes() for path in sorted(run_dir.rglob("*")) if path.is_file()
    }
    with pytest.raises(InputValidationError) as raised:
        _renormalize(config_path, caller)
    files_after = {
        str(path): path.read_bytes() for path in sorted(run_dir.rglob("*")) if path.is_file()
    }
    assert files_after == files_before, "a refused run wrote something"
    return raised.value, files_after


@needs_bcftools
def test_a_run_without_a_manifest_is_refused(tmp_path: Path) -> None:
    def setup(config_path: Path) -> Path:
        run_dir = _write_caller_run(config_path, "freebayes")
        (run_dir / "run_manifest.json").unlink()
        return run_dir

    error, _ = _refusal(tmp_path, "freebayes", setup=setup)
    assert error.code == "IBS_RENORMALIZE_MANIFEST_MISSING"


@needs_bcftools
def test_a_dry_run_manifest_is_refused(tmp_path: Path) -> None:
    """A dry run's outputs are placeholders; there is no caller output to normalize."""
    error, _ = _refusal(
        tmp_path,
        "freebayes",
        setup=lambda config_path: _write_caller_run(config_path, "freebayes", dry_run=True),
    )
    assert error.code == "IBS_RENORMALIZE_DRY_RUN_MANIFEST"


@needs_bcftools
def test_a_manifest_for_another_caller_is_refused(tmp_path: Path) -> None:
    error, _ = _refusal(
        tmp_path,
        "freebayes",
        setup=lambda config_path: _write_caller_run(
            config_path, "freebayes", manifest_caller="deepvariant_glnexus"
        ),
    )
    assert error.code == "IBS_RENORMALIZE_CALLER_MISMATCH"


@needs_bcftools
def test_a_run_whose_raw_vcf_is_gone_is_refused(tmp_path: Path) -> None:
    def setup(config_path: Path) -> Path:
        run_dir = _write_caller_run(config_path, "freebayes")
        (run_dir / "raw.vcf.gz").unlink()
        return run_dir

    error, _ = _refusal(tmp_path, "freebayes", setup=setup)
    assert error.code == "IBS_RENORMALIZE_RAW_VCF_MISSING"


@needs_bcftools
def test_a_raw_vcf_that_does_not_validate_is_refused(tmp_path: Path) -> None:
    """The raw VCF is checked as the runner checks it: samples, index, rows.

    Written that way by the run itself, so it is unchanged since and only the
    validation can refuse it.
    """

    def setup(config_path: Path) -> Path:
        return _write_caller_run(config_path, "freebayes", raw_samples=tuple(reversed(_SAMPLES)))

    error, _ = _refusal(tmp_path, "freebayes", setup=setup)
    assert error.code == "IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH"


@needs_bcftools
def test_a_raw_vcf_without_records_is_normalized_again(tmp_path: Path) -> None:
    """A caller that found nothing wrote a valid run, and it renormalizes as one."""
    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes", raw_rows="")

    _renormalize(config_path, "freebayes")

    assert _records(run_dir / "normalized.vcf.gz") == []
    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["superseded_normalizations"]) == 1


@needs_bcftools
def test_a_manifest_without_its_fingerprint_sidecar_is_refused(tmp_path: Path) -> None:
    """Re-fingerprinting needs the inputs the run recorded; nothing else may stand in."""

    def setup(config_path: Path) -> Path:
        run_dir = _write_caller_run(config_path, "freebayes")
        fingerprint_sidecar_path(run_dir / "run_manifest.json").unlink()
        return run_dir

    error, _ = _refusal(tmp_path, "freebayes", setup=setup)
    assert error.code == "IBS_RENORMALIZE_MANIFEST_SIDECAR_MISSING"


@needs_bcftools
def test_an_unknown_toolkit_commit_is_refused(tmp_path: Path) -> None:
    """The new block has to say which code normalized, or it is not provenance."""
    from snp_pipeline.pop_renormalize import renormalize_pop_caller_run

    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    manifest = (run_dir / "run_manifest.json").read_bytes()
    config = load_population_config(config_path, project_root=tmp_path)

    with (
        patch("snp_pipeline.pop_renormalize.toolkit_checkout", return_value=None),
        pytest.raises(InputValidationError) as raised,
    ):
        renormalize_pop_caller_run(config, caller="freebayes")

    assert raised.value.code == "IBS_RENORMALIZE_TOOLKIT_COMMIT_UNKNOWN"
    assert (run_dir / "run_manifest.json").read_bytes() == manifest


@needs_bcftools
def test_the_caller_execution_lock_is_held_while_it_normalizes(tmp_path: Path) -> None:
    """A caller run writing the same directory would otherwise race it."""
    from snp_pipeline import pop_renormalize

    config_path = _write_study(tmp_path)
    _write_caller_run(config_path, "freebayes")
    # The lock of the run config's outputs.root, which caller runs on it take.
    lock_path = tmp_path / "results" / "ibs_population_benchmark" / ".caller_execution.lock"
    held: list[bool] = []
    real = pop_renormalize.write_canonical_normalized_vcf

    def normalize(*args, **kwargs):
        with lock_path.open("a+", encoding="utf-8") as handle:
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                held.append(True)
            else:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
                held.append(False)
        return real(*args, **kwargs)

    with patch("snp_pipeline.pop_renormalize.write_canonical_normalized_vcf", side_effect=normalize):
        _renormalize(config_path, "freebayes")

    assert held == [True]


@needs_bcftools
def test_the_bundle_reads_a_renormalized_run(tmp_path: Path) -> None:
    """superseded_normalizations is a key the bundle has never seen; it must not mind."""
    from snp_pipeline.pop_bundle import build_pop_experiment_bundle

    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    (run_dir / "runtime.tsv").write_text(
        "schema_version\tcaller\tcaller_engine\tpartition_id\truntime_seconds\n"
        "ibs-freebayes-population-run-v1\tfreebayes\tfreebayes\t0001_chr1\t1.5\n",
        encoding="utf-8",
    )
    _renormalize(config_path, "freebayes")
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_experiment_bundle(config)

    bundle = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    (run,) = [run for run in bundle["caller_runs"] if run["caller"] == "freebayes"]
    assert run["outputs"]["normalized_vcf"].endswith("callers/freebayes/normalized.vcf.gz")
    assert run["schema_version"] == "ibs-freebayes-population-run-v1"


def test_the_command_line_names_the_caller_and_defaults_the_run_directory(tmp_path: Path) -> None:
    from snp_pipeline import pop_renormalize

    config_path = _write_study(tmp_path)
    calls = []

    def record(config, **kwargs):
        calls.append((config.project_root, kwargs))
        return pop_renormalize.PopCallerRenormalizationResult(
            manifest_path=Path("m"), normalized_vcf=Path("n"), superseded_count=1
        )

    with patch("snp_pipeline.pop_renormalize.renormalize_pop_caller_run", side_effect=record):
        assert pop_renormalize.main(["--config", str(config_path), "--caller", "freebayes"]) == 0

    ((root, kwargs),) = calls
    assert root == tmp_path
    assert kwargs == {"caller": "freebayes", "run_dir": None, "bcftools": "bcftools"}


def test_the_toolkit_commit_is_the_checkout_this_module_runs_from() -> None:
    from snp_pipeline.pop_renormalize import toolkit_checkout

    root = Path(__file__).resolve().parents[1]
    if not (root / ".git").exists():
        assert toolkit_checkout() is None
        return
    head = subprocess.run(
        ["git", "-C", str(root), "rev-parse", "HEAD"], check=True, capture_output=True, text=True
    ).stdout.strip()

    checkout = toolkit_checkout()

    assert checkout is not None
    assert checkout["commit"] == head
    assert isinstance(checkout["tree_dirty"], bool)


def test_the_bcftools_version_is_read_from_bcftools_itself(tmp_path: Path) -> None:
    from snp_pipeline.errors import CallerExecutionError
    from snp_pipeline.pop_renormalize import bcftools_versions

    fake = tmp_path / "bcftools"
    fake.write_text(
        "#!/bin/sh\necho 'bcftools 1.24'\necho 'Using htslib 1.24.1'\necho 'Copyright'\n",
        encoding="ascii",
    )
    fake.chmod(0o755)
    assert bcftools_versions(str(fake)) == {"bcftools_version": "1.24", "htslib_version": "1.24.1"}

    fake.write_text("#!/bin/sh\necho 'something else'\n", encoding="ascii")
    with pytest.raises(CallerExecutionError) as raised:
        bcftools_versions(str(fake))
    assert raised.value.code == "IBS_RENORMALIZE_BCFTOOLS_VERSION_UNREADABLE"


@needs_bcftools
def test_a_run_dir_whose_manifest_names_files_elsewhere_is_refused(tmp_path: Path) -> None:
    """--run-dir names where to work; it must not write the VCF another directory holds.

    A copy of a run keeps a manifest naming the original's files, so normalizing
    "the copy" would rewrite the live run's normalized.vcf.gz under the copy's
    manifest. Every output the manifest names, and the raw VCF it reads, has to
    be inside the run directory it was given.
    """
    from snp_pipeline.pop_renormalize import renormalize_pop_caller_run

    config_path = _write_study(tmp_path)
    live = _write_caller_run(config_path, "join_per_sample")
    copy = tmp_path / "elsewhere" / "join_copy"
    shutil.copytree(live, copy)
    snapshot = {
        str(path): path.read_bytes()
        for directory in (live, copy)
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }
    config = load_population_config(config_path, project_root=tmp_path)

    with (
        patch("snp_pipeline.pop_renormalize.toolkit_checkout", return_value=dict(_TOOLKIT)),
        pytest.raises(InputValidationError) as raised,
    ):
        renormalize_pop_caller_run(config, caller="join_per_sample", run_dir=copy)

    assert raised.value.code == "IBS_RENORMALIZE_OUTPUT_OUTSIDE_RUN_DIR"
    assert str(live / "normalized.vcf.gz") in str(raised.value)
    assert {
        str(path): path.read_bytes()
        for directory in (live, copy)
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    } == snapshot


def _recorded_inputs(run_dir: Path, root: Path) -> list[Path]:
    sidecar = load_dependency_fingerprint(
        fingerprint_sidecar_path(run_dir / "run_manifest.json"), project_root=root
    )
    assert sidecar is not None
    return [
        Path(entry["path"]) if Path(entry["path"]).is_absolute() else root / entry["path"]
        for entry in sidecar.payload["inputs"]
    ]


@needs_bcftools
def test_inputs_that_only_lost_their_sub_second_mtime_are_accepted(tmp_path: Path) -> None:
    """The study's runs are in this state: every input copied with whole-second mtimes."""
    import os

    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    for path in _recorded_inputs(run_dir, tmp_path):
        stat = path.stat()
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns - stat.st_mtime_ns % 10**9))

    result = _renormalize(config_path, "freebayes")

    assert result.superseded_count == 1


@needs_bcftools
@pytest.mark.parametrize("change", ("records_removed", "mtime_moved", "input_deleted"))
def test_an_input_that_changed_since_the_run_is_refused(tmp_path: Path, change: str) -> None:
    """Re-fingerprinting over a changed input would bless whatever is there now.

    Review found the command accepting a raw.vcf.gz with records removed and
    fingerprinting the manifest over it. Size and whole-second mtime have to be
    what the run recorded, and every input it recorded has to still be there.
    """
    import os

    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    raw = run_dir / "raw.vcf.gz"
    changed = raw
    if change == "records_removed":
        _bgzip_vcf(raw, _RAW_ROWS.splitlines(keepends=True)[1])
    elif change == "mtime_moved":
        stat = raw.stat()
        os.utime(raw, ns=(stat.st_atime_ns, stat.st_mtime_ns + 5 * 10**9))
    else:
        changed = run_dir / "inputs" / "bams.list"
        changed.unlink()
    manifest = (run_dir / "run_manifest.json").read_bytes()
    normalized = (run_dir / "normalized.vcf.gz").read_bytes()

    with pytest.raises(InputValidationError) as raised:
        _renormalize(config_path, "freebayes")

    assert raised.value.code == "IBS_RENORMALIZE_INPUT_CHANGED"
    assert str(changed) in str(raised.value)
    assert (run_dir / "run_manifest.json").read_bytes() == manifest
    assert (run_dir / "normalized.vcf.gz").read_bytes() == normalized


_FAKE_BCFTOOLS = """#!{python}
import os, subprocess, sys
argv = sys.argv[1:]
counter = os.environ["FAKE_BCFTOOLS_COUNTER"]
if argv[:1] == ["--version"]:
    step = "version"
elif argv[:1] == ["query"]:
    with open(counter, "a") as handle:
        handle.write("q")
    step = "query_" + str(len(open(counter).read()))
elif argv[:1] == ["view"]:
    step = "view"
elif argv[:1] == ["index"]:
    step = "index"
elif "IBS_REALIGNED_FROM" in argv:
    step = "realign"
elif "-a" in argv:
    step = "atomize"
elif "-m" in argv:
    step = "split"
else:
    step = "other"
if step == os.environ["FAKE_BCFTOOLS_FAIL"]:
    sys.stderr.write("fake bcftools fails at " + step + "\\n")
    sys.exit(1)
sys.exit(subprocess.run([{real!r}, *argv]).returncode)
"""

# Every bcftools call the command makes, in order: the raw VCF's validation,
# the version, the four normalization passes and the index, the new VCF's
# validation.
_BCFTOOLS_STEPS = (
    "query_1", "version", "view", "realign", "atomize", "split", "index", "query_2",
)


def _run_files(run_dir: Path) -> dict[str, bytes]:
    return {
        str(path.relative_to(run_dir)): path.read_bytes()
        for path in sorted(run_dir.rglob("*"))
        if path.is_file()
    }


@needs_bcftools
@pytest.mark.parametrize("step", _BCFTOOLS_STEPS)
def test_a_failure_at_any_bcftools_step_leaves_the_run_as_it_was(
    tmp_path: Path, step: str
) -> None:
    """Nothing the manifest names is replaced until everything new exists.

    The normalization used to delete normalized.vcf.gz and its index before it
    started, under a manifest that still named them, and a failure after it
    finished left the new VCF under the old block.
    """
    import os
    import sys

    from snp_pipeline.errors import CallerExecutionError, PipelineError

    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    fake = tmp_path / "fake-bcftools"
    fake.write_text(
        _FAKE_BCFTOOLS.format(python=sys.executable, real=shutil.which("bcftools")),
        encoding="utf-8",
    )
    fake.chmod(0o755)
    before = _run_files(run_dir)

    with (
        patch.dict(
            os.environ,
            {"FAKE_BCFTOOLS_FAIL": step, "FAKE_BCFTOOLS_COUNTER": str(tmp_path / "count")},
        ),
        pytest.raises((PipelineError, CallerExecutionError)),
    ):
        _renormalize(config_path, "freebayes", bcftools=str(fake))

    assert _run_files(run_dir) == before
    assert [path.name for path in run_dir.iterdir() if path.name.startswith(".")] == []


@needs_bcftools
def test_a_failure_after_normalizing_leaves_the_run_as_it_was(tmp_path: Path) -> None:
    """The last thing that can fail is writing the manifest; it too leaves nothing half done."""
    config_path = _write_study(tmp_path)
    run_dir = _write_caller_run(config_path, "freebayes")
    before = _run_files(run_dir)

    with (
        patch(
            "snp_pipeline.pop_renormalize.write_dependency_fingerprint",
            side_effect=OSError("disk full"),
        ),
        pytest.raises(OSError),
    ):
        _renormalize(config_path, "freebayes")

    assert _run_files(run_dir) == before
    assert [path.name for path in run_dir.iterdir() if path.name.startswith(".")] == []


def test_a_staged_json_artifact_fingerprints_as_the_one_written_in_place(tmp_path: Path) -> None:
    """The staged manifest has to be what write_fingerprinted_json_artifact would write."""
    from snp_pipeline.population import json_artifact_fingerprint

    source = tmp_path / "input.txt"
    source.write_text("x\n", encoding="ascii")
    payload = {"schema_version": "test-v1", "value": 1}
    arguments = {
        "artifact_type": "caller_run_manifest",
        "input_paths": (source,),
        "project_root": tmp_path,
        "parameters": {"caller": "freebayes"},
    }
    written = write_fingerprinted_json_artifact(tmp_path / "manifest.json", payload, **arguments)

    text, staged = json_artifact_fingerprint(tmp_path / "manifest.json", payload, **arguments)

    assert text == (tmp_path / "manifest.json").read_text(encoding="utf-8")
    assert staged == written


@needs_bcftools
def test_renormalization_keeps_the_records_of_the_caller_s_accepted_filters(
    tmp_path: Path,
) -> None:
    """deepvariant_glnexus accepts MONOALLELIC and keeps the deletion at 30;
    freebayes, with no list, renormalizes the same raw VCF without it."""
    config_path = _write_study(tmp_path)
    config_path.write_text(
        config_path.read_text(encoding="utf-8")
        + "comparison:\n  accepted_filters:\n    deepvariant_glnexus: [MONOALLELIC]\n",
        encoding="utf-8",
    )
    rows = _RAW_ROWS + f"{_CONTIG}\t30\t.\tTT\tT\t50\tMONOALLELIC\t.\tGT\t1/1\t./.\t0/0\n"
    for caller in ("deepvariant_glnexus", "freebayes"):
        _write_caller_run(config_path, caller, raw_rows=rows)

    kept = {}
    for caller in ("deepvariant_glnexus", "freebayes"):
        result = _renormalize(config_path, caller)
        manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
        kept[caller] = (
            manifest["normalization"]["filter"],
            # The deletion, left-aligned in the run of T; no other record is 1/1.
            any(
                len(ref) == 2 and len(alt) == 1 and genotypes[0] == "1/1"
                for _, ref, alt, genotypes in _records(
                    result.manifest_path.parent / "normalized.vcf.gz"
                )
            ),
        )

    assert kept == {
        "deepvariant_glnexus": ("PASS,.,MONOALLELIC", True),
        "freebayes": ("PASS,.", False),
    }
