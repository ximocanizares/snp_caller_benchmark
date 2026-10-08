from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_bundle import (
    POP_BUNDLE_SCHEMA_VERSION,
    POP_EFFECTIVE_CONFIG_SCHEMA_VERSION,
    POP_RUNTIME_SCHEMA_VERSION,
    build_pop_experiment_bundle,
)
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config


def test_build_pop_experiment_bundle_writes_global_manifest_and_runtime(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    output_root = tmp_path / "results" / "ibs_population_benchmark"
    _write_caller_bundle(
        output_root,
        caller="freebayes",
        caller_engine="freebayes",
        mode="population_multisample_partitioned",
        runtime_rows=[
            {
                "schema_version": "ibs-freebayes-population-run-v1",
                "caller": "freebayes",
                "caller_engine": "freebayes",
                "partition_id": "0001_chr1",
                "chrom": "chr1",
                "runtime_seconds": "1.2",
                "wall_seconds": "1.2",
                "peak_rss_mb": "10",
                "exit_code": "0",
                "skipped": "false",
                "output_vcf": "results/ibs_population_benchmark/callers/freebayes/parts/0001_chr1/raw.vcf.gz",
            }
        ],
    )
    _write_caller_bundle(
        output_root,
        caller="pop_var_caller_high_fidelity",
        caller_engine="pop_var_caller",
        mode="population_psp_cohort",
        runtime_rows=[
            {
                "schema_version": "ibs-pop-var-caller-population-run-v1",
                "caller": "pop_var_caller_high_fidelity",
                "caller_engine": "pop_var_caller",
                "stage": "pileup",
                "sample_id": "S1",
                "runtime_seconds": "2.0",
                "wall_seconds": "2.0",
                "peak_rss_mb": "20",
                "exit_code": "0",
                "skipped": "false",
                "output_path": (
                    "results/ibs_population_benchmark/callers/"
                    "pop_var_caller_high_fidelity/intermediate/S1.psp"
                ),
            }
        ],
    )
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_experiment_bundle(
        config,
        output_root=output_root,
        created_at="2026-07-07T00:00:00Z",
    )

    assert result.caller_manifest_count == 2
    assert result.missing_callers == (
        "gatk_combinegvcfs_by_chrom",
        "deepvariant_glnexus",
        "pop_var_caller_low_fidelity",
    )
    assert result.manifest_path == output_root / "run_manifest.json"
    assert fingerprint_sidecar_path(result.manifest_path).exists()
    assert fingerprint_sidecar_path(result.effective_config_path).exists()
    assert fingerprint_sidecar_path(result.runtime_table_path).exists()
    assert fingerprint_sidecar_path(output_root / "inputs" / "samples.tsv").exists()
    assert fingerprint_sidecar_path(output_root / "inputs" / "regions.bed").exists()

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == POP_BUNDLE_SCHEMA_VERSION
    assert manifest["benchmark_id"] == "test_ibs"
    assert manifest["expected_callers"] == [
        "freebayes",
        "gatk_combinegvcfs_by_chrom",
        "deepvariant_glnexus",
        "pop_var_caller_high_fidelity",
        "pop_var_caller_low_fidelity",
    ]
    assert [run["caller"] for run in manifest["caller_runs"]] == [
        "freebayes",
        "pop_var_caller_high_fidelity",
    ]
    assert manifest["tables"]["runtime"]["path"] == "results/ibs_population_benchmark/tables/runtime.tsv"
    assert manifest["tables"]["runtime"]["exists"] is True
    assert manifest["tables"]["allele_concordance"]["exists"] is False
    assert manifest["inputs"]["samples"]["exists"] is True
    assert manifest["config"]["effective_config"] == "results/ibs_population_benchmark/config/effective_config.yaml"

    effective = yaml.safe_load(result.effective_config_path.read_text(encoding="utf-8"))
    assert effective["schema_version"] == POP_EFFECTIVE_CONFIG_SCHEMA_VERSION
    assert effective["sample_count"] == 2
    assert effective["effective_paths"]["regions_bed"] == "regions.bed"

    runtime_rows = list(csv.DictReader(result.runtime_table_path.open(encoding="utf-8"), delimiter="\t"))
    assert [row["schema_version"] for row in runtime_rows] == [
        POP_RUNTIME_SCHEMA_VERSION,
        POP_RUNTIME_SCHEMA_VERSION,
    ]
    assert {(row["caller"], row["caller_engine"]) for row in runtime_rows} == {
        ("freebayes", "freebayes"),
        ("pop_var_caller_high_fidelity", "pop_var_caller"),
    }
    assert runtime_rows[0]["source_runtime"] == "results/ibs_population_benchmark/callers/freebayes/runtime.tsv"
    assert runtime_rows[0]["output_path"].endswith("freebayes/parts/0001_chr1/raw.vcf.gz")


def test_build_pop_experiment_bundle_writes_header_only_runtime_when_no_callers(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_experiment_bundle(
        config,
        output_root=tmp_path / "results" / "ibs_population_benchmark",
        created_at="2026-07-07T00:00:00Z",
    )

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert result.caller_manifest_count == 0
    assert set(result.missing_callers) == set(manifest["expected_callers"])
    assert result.runtime_table_path.read_text(encoding="utf-8").startswith(
        "schema_version\tcaller\tcaller_engine\tsource_runtime"
    )


# The two keys a pop_var_caller arm was configured under before the caller was
# rewritten. Archived configurations still carry them.
LEGACY_POP_VAR_CALLER_BLOCKS = (
    "  pop_var_caller_high_fidelity:\n"
    "    label: pop_var_caller_high_fidelity\n"
    "  pop_var_caller_low_fidelity:\n"
    "    label: pop_var_caller_low_fidelity\n"
)


def _write_population_config(
    tmp_path: Path,
    *,
    pop_var_caller_blocks: str = LEGACY_POP_VAR_CALLER_BLOCKS,
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t5\nchr2\t10\t20\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in ("S1", "S2"):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "  population: IBS\n"
        "  variant_types: [SNP, INDEL]\n"
        "reference:\n"
        "  build: GRCh38\n"
        f"  fasta: {reference}\n"
        f"  fai: {fai}\n"
        "regions:\n"
        f"  bed: {bed}\n"
        "  label: synthetic\n"
        "inputs:\n"
        f"  sample_table: {samples}\n"
        "callers:\n"
        "  freebayes:\n"
        "    label: freebayes\n"
        "    partitioning:\n"
        "      strategy: chromosome_from_bed\n"
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "    joint_calling: combine_gvcfs\n"
        "    partitioning:\n"
        "      strategy: chromosome_from_bed\n"
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        f"{pop_var_caller_blocks}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n",
        encoding="utf-8",
    )
    return config


def _write_caller_bundle(
    output_root: Path,
    *,
    caller: str,
    caller_engine: str,
    mode: str,
    runtime_rows: list[dict[str, str]],
    dry_run: bool = True,
    manifest_fields: dict[str, object] | None = None,
) -> None:
    caller_dir = output_root / "callers" / caller
    caller_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": f"{caller}-run-v1",
        "caller": caller,
        "caller_engine": caller_engine,
        "mode": mode,
        "dry_run": dry_run,
        "sample_count": 2,
        "outputs": {
            "raw_vcf": f"results/ibs_population_benchmark/callers/{caller}/raw.vcf.gz",
            "normalized_vcf": f"results/ibs_population_benchmark/callers/{caller}/normalized.vcf.gz",
        },
        "resources": {"wall_seconds": 1.0},
        **(manifest_fields or {}),
    }
    (caller_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    fieldnames = sorted({field for row in runtime_rows for field in row})
    with (caller_dir / "runtime.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(runtime_rows)


def test_the_global_runtime_table_says_which_rows_came_from_a_dry_run(
    tmp_path: Path,
) -> None:
    """A planned stage and a stage that ran must not be indistinguishable.

    The consolidated table is what a runtime comparison between callers reads.
    A dry run records 0.0 for every stage because nothing executed, and with no
    column saying so those zeros sit beside real measurements looking like a
    caller that was very fast.
    """
    config_path = _write_population_config(tmp_path)
    output_root = tmp_path / "results" / "ibs_population_benchmark"
    _write_caller_bundle(
        output_root,
        caller="freebayes",
        caller_engine="freebayes",
        mode="population_multisample_partitioned",
        dry_run=False,
        runtime_rows=[
            {
                "caller": "freebayes",
                "stage": "freebayes",
                "runtime_seconds": "1800.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
    )
    _write_caller_bundle(
        output_root,
        caller="gatk_joint_genotyping",
        caller_engine="gatk",
        mode="population_joint_genotyping",
        dry_run=True,
        runtime_rows=[
            {
                "caller": "gatk_joint_genotyping",
                "stage": "haplotype_caller",
                "runtime_seconds": "0.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
    )

    build_pop_experiment_bundle(load_population_config(config_path, project_root=tmp_path))

    runtime_table = output_root / "tables" / "runtime.tsv"
    with runtime_table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    by_caller = {row["caller"]: row for row in rows}
    assert by_caller["freebayes"]["dry_run"] == "false"
    assert by_caller["gatk_joint_genotyping"]["dry_run"] == "true"


def test_the_bundle_expects_the_pop_var_caller_arm_a_current_config_declares(
    tmp_path: Path,
) -> None:
    """``callers.pop_var_caller`` is how a run configures the rewritten caller.

    The bundle only recognised the two fidelity keys of the caller it
    replaced, so a configuration naming the current arm recorded three
    expected callers beside four caller runs, and the dashboard's overview --
    which lists ``expected_callers`` -- showed three callers for a run of four.
    """
    config_path = _write_population_config(
        tmp_path,
        pop_var_caller_blocks="  pop_var_caller:\n    label: pop_var_caller\n",
    )
    output_root = tmp_path / "results" / "ibs_population_benchmark"
    _write_caller_bundle(
        output_root,
        caller="pop_var_caller",
        caller_engine="pop_var_caller",
        mode="population_repeat_catalog_cohort",
        runtime_rows=[
            {
                "caller": "pop_var_caller",
                "caller_engine": "pop_var_caller",
                "stage": "call",
                "runtime_seconds": "2.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
    )

    result = build_pop_experiment_bundle(
        load_population_config(config_path, project_root=tmp_path),
        output_root=output_root,
        created_at="2026-07-07T00:00:00Z",
    )

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["expected_callers"] == [
        "freebayes",
        "gatk_combinegvcfs_by_chrom",
        "deepvariant_glnexus",
        "pop_var_caller",
    ]
    assert manifest["summary"]["expected_caller_count"] == 4
    assert "pop_var_caller" not in manifest["missing_callers"]
    assert result.missing_callers == (
        "freebayes",
        "gatk_combinegvcfs_by_chrom",
        "deepvariant_glnexus",
    )


def test_a_pop_var_caller_block_carrying_another_callers_label_is_refused(
    tmp_path: Path,
) -> None:
    """Recognised the way the other callers are: by key, with its label checked.

    A block whose label names another arm would otherwise put a caller into
    ``expected_callers`` that no run under that key can produce.
    """
    config_path = _write_population_config(
        tmp_path,
        pop_var_caller_blocks=(
            "  pop_var_caller:\n    label: pop_var_caller_high_fidelity\n"
        ),
    )

    with pytest.raises(InputValidationError) as exc_info:
        build_pop_experiment_bundle(
            load_population_config(config_path, project_root=tmp_path),
            output_root=tmp_path / "results" / "ibs_population_benchmark",
            created_at="2026-07-07T00:00:00Z",
        )

    assert exc_info.value.code == "IBS_CANONICAL_CALLER_LABEL_MISMATCH"
    assert exc_info.value.context["field"] == "callers.pop_var_caller.label"


DEVELOPMENT_IMAGE = {
    "container_image": "localhost/snp-pipeline:py3.13.12",
    "container_image_id": "0123456789abcdef" * 4,
    "container_image_digest": "sha256:" + "d" * 64,
}


def test_each_caller_run_names_the_caller_it_ran_as_a_giab_run_does(tmp_path: Path) -> None:
    """GIAB's consolidated manifest and runtime table carry each run's caller
    version and image; the IBS ones carry them the same way.

    A caller manifest written before runs recorded either -- the archived
    baseline's -- still reads, with the fields empty rather than guessed, and
    its schema_version says why they are empty.
    """
    config_path = _write_population_config(
        tmp_path,
        pop_var_caller_blocks="  pop_var_caller:\n    label: pop_var_caller\n",
    )
    output_root = tmp_path / "results" / "ibs_population_benchmark"
    _write_caller_bundle(
        output_root,
        caller="pop_var_caller",
        caller_engine="pop_var_caller",
        mode="population_psp_cohort",
        dry_run=False,
        runtime_rows=[
            {
                "caller": "pop_var_caller",
                "caller_engine": "pop_var_caller",
                "stage": "call-from-psps",
                "runtime_seconds": "2.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
        manifest_fields={
            "schema_version": "ibs-pop-var-caller-population-run-v3",
            "caller_version": "a" * 40,
            "caller_tree_dirty": True,
            "caller_checkout": "/path/to/pop_var_caller",
            **DEVELOPMENT_IMAGE,
        },
    )
    _write_caller_bundle(
        output_root,
        caller="deepvariant_glnexus",
        caller_engine="deepvariant_glnexus",
        mode="deepvariant_gvcf_glnexus_partitioned",
        dry_run=False,
        runtime_rows=[
            {
                "caller": "deepvariant_glnexus",
                "stage": "DeepVariant",
                "runtime_seconds": "3.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
        manifest_fields={
            "schema_version": "ibs-deepvariant-glnexus-population-run-v2",
            "caller_version": "1.10.0",
            "container_image": "docker.io/google/deepvariant:1.10.0",
            "container_image_id": "f" * 64,
            "container_image_digest": "sha256:" + "e" * 64,
            "glnexus": {"caller_version": "v1.4.1-0-g68e25e5", **DEVELOPMENT_IMAGE},
        },
    )
    # As the archived baseline wrote it: no caller version, no image.
    _write_caller_bundle(
        output_root,
        caller="freebayes",
        caller_engine="freebayes",
        mode="population_multisample_partitioned",
        dry_run=False,
        runtime_rows=[
            {
                "caller": "freebayes",
                "stage": "freebayes",
                "runtime_seconds": "1.0",
                "exit_code": "0",
                "skipped": "false",
            }
        ],
        manifest_fields={"schema_version": "ibs-freebayes-population-run-v1"},
    )

    result = build_pop_experiment_bundle(
        load_population_config(config_path, project_root=tmp_path),
        output_root=output_root,
        created_at="2026-10-03T00:00:00Z",
    )

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == POP_BUNDLE_SCHEMA_VERSION
    assert POP_BUNDLE_SCHEMA_VERSION != "ibs-population-benchmark-bundle-v1"
    runs = {run["caller"]: run for run in manifest["caller_runs"]}
    assert runs["pop_var_caller"]["schema_version"] == "ibs-pop-var-caller-population-run-v3"
    assert runs["pop_var_caller"]["caller_version"] == "a" * 40
    assert runs["pop_var_caller"]["caller_tree_dirty"] is True
    assert runs["pop_var_caller"]["container_image"] == DEVELOPMENT_IMAGE["container_image"]
    assert runs["pop_var_caller"]["container_image_id"] == DEVELOPMENT_IMAGE["container_image_id"]
    assert runs["pop_var_caller"]["container_image_digest"] == (
        DEVELOPMENT_IMAGE["container_image_digest"]
    )
    assert runs["deepvariant_glnexus"]["caller_version"] == "1.10.0"
    assert runs["deepvariant_glnexus"]["glnexus"]["caller_version"] == "v1.4.1-0-g68e25e5"
    assert runs["freebayes"]["schema_version"] == "ibs-freebayes-population-run-v1"
    assert runs["freebayes"]["caller_version"] is None
    assert runs["freebayes"]["container_image_digest"] is None

    assert POP_RUNTIME_SCHEMA_VERSION != "ibs-population-runtime-v2"
    with result.runtime_table_path.open(encoding="utf-8", newline="") as handle:
        rows = {row["caller"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert rows["pop_var_caller"]["caller_version"] == "a" * 40
    assert rows["pop_var_caller"]["container_image"] == DEVELOPMENT_IMAGE["container_image"]
    assert rows["deepvariant_glnexus"]["container_image"] == "docker.io/google/deepvariant:1.10.0"
    assert rows["freebayes"]["caller_version"] == ""
    assert rows["freebayes"]["container_image"] == ""


def test_the_glnexus_rows_of_the_runtime_table_are_credited_to_glnexus(tmp_path: Path) -> None:
    """deepvariant_glnexus runs two tools in two images. Its DeepVariant rows
    carry DeepVariant's version and image; its GLnexus rows GLnexus's, from
    the manifest's glnexus object, not the top-level fields that describe
    DeepVariant."""
    config_path = _write_population_config(tmp_path)
    output_root = tmp_path / "results" / "ibs_population_benchmark"
    _write_caller_bundle(
        output_root,
        caller="deepvariant_glnexus",
        caller_engine="deepvariant_glnexus",
        mode="deepvariant_gvcf_glnexus_partitioned",
        dry_run=False,
        runtime_rows=[
            {
                "caller": "deepvariant_glnexus",
                "stage": stage,
                "sample_id": sample_id,
                "runtime_seconds": "3.0",
                "exit_code": "0",
                "skipped": "false",
            }
            for stage, sample_id in (("DeepVariant", "S1"), ("GLnexus", ""))
        ],
        manifest_fields={
            "schema_version": "ibs-deepvariant-glnexus-population-run-v2",
            "caller_version": "1.10.0",
            "container_image": "docker.io/google/deepvariant:1.10.0",
            "container_image_id": "f" * 64,
            "container_image_digest": "sha256:" + "e" * 64,
            "glnexus": {"caller_version": "v1.4.1-0-g68e25e5", **DEVELOPMENT_IMAGE},
        },
    )

    result = build_pop_experiment_bundle(
        load_population_config(config_path, project_root=tmp_path),
        output_root=output_root,
        created_at="2026-10-03T00:00:00Z",
    )

    with result.runtime_table_path.open(encoding="utf-8", newline="") as handle:
        rows = {row["stage"]: row for row in csv.DictReader(handle, delimiter="\t")}
    # v3 tables credited these rows to DeepVariant; the same columns mean
    # something else now, so the version says so.
    assert POP_RUNTIME_SCHEMA_VERSION not in {"ibs-population-runtime-v2", "ibs-population-runtime-v3"}
    assert {row["schema_version"] for row in rows.values()} == {POP_RUNTIME_SCHEMA_VERSION}
    assert (rows["DeepVariant"]["caller_version"], rows["DeepVariant"]["container_image"]) == (
        "1.10.0",
        "docker.io/google/deepvariant:1.10.0",
    )
    assert (rows["GLnexus"]["caller_version"], rows["GLnexus"]["container_image"]) == (
        "v1.4.1-0-g68e25e5",
        DEVELOPMENT_IMAGE["container_image"],
    )
