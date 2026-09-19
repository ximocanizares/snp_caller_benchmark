from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from snp_pipeline.benchmark.happy import load_happy_summary


def _write_minimal_happy_fixture(tmp_path: Path) -> tuple[Path, Path, Path, Path]:
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\n" + "A" * 100 + "\n", encoding="utf-8")
    # Keep the fixture self-contained for hap.py installations that expect an
    # existing FASTA index.
    (tmp_path / "reference.fa.fai").write_text("chr1\t100\t6\t100\t101\n", encoding="utf-8")

    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t100\n", encoding="utf-8")

    truth = tmp_path / "truth.vcf"
    truth.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##contig=<ID=chr1,length=100>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
                "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT\t0/1",
                "chr1\t20\t.\tA\tG\t50\tPASS\t.\tGT\t0/1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    query = tmp_path / "query.vcf"
    query.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##contig=<ID=chr1,length=100>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
                "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT\t0/1",
                "chr1\t30\t.\tA\tT\t50\tPASS\t.\tGT\t0/1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return reference, regions, truth, query


def test_real_happy_summary_fixture_when_happy_is_available(tmp_path: Path) -> None:
    happy_bin = os.environ.get("HAPPY_BIN")
    if not happy_bin:
        pytest.skip("Set HAPPY_BIN to run the real hap.py integration fixture.")
    resolved_happy = shutil.which(happy_bin) or happy_bin
    if not Path(resolved_happy).exists() and shutil.which(resolved_happy) is None:
        pytest.skip(f"hap.py executable not found: {happy_bin}")

    reference, regions, truth, query = _write_minimal_happy_fixture(tmp_path)
    output_prefix = tmp_path / "happy" / "comparison"
    output_prefix.parent.mkdir()
    engine = os.environ.get("HAPPY_ENGINE", "vcfeval")

    subprocess.run(
        [
            resolved_happy,
            str(truth),
            str(query),
            "-f",
            str(regions),
            "-r",
            str(reference),
            "-o",
            str(output_prefix),
            f"--engine={engine}",
        ],
        check=True,
        timeout=120,
    )

    summary = output_prefix.with_suffix(".summary.csv")
    assert summary.exists()

    records = load_happy_summary(
        summary,
        caller="freebayes",
        run_id="happy_fixture",
        sample_id="HG002",
        family_role="child",
        region_stratum="MINIMAL_BED",
        coverage=30.0,
        filters=("ALL", "PASS"),
    )

    snp_pass = next(
        record
        for record in records
        if record.variant_type == "SNP" and record.filter_mode == "PASS"
    )
    assert snp_pass.truth_tp == 1
    assert snp_pass.fn == 1
    assert snp_pass.fp == 1
