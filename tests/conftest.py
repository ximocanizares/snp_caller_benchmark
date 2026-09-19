"""Shared fixtures.

The data layout is per-machine configuration now, so tests declare a layout of
their own instead of asserting against whichever machine happens to run them.
That is the point of the change: a test pinned to one machine's paths is how
the two checkouts started overwriting each other.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.project_config import MachineConfig, load_machine_config

SAMPLES = ("HG002", "HG003", "HG004")

_TEMPLATE = """
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
references:
  grch38_giab:
    fasta: ${{source}}/ref.fa
    repeat_catalog: ${{data}}/ref.repeats.parquet
datasets:
  giab_trio:
    reference: grch38_giab
    samples:
{samples}
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.seed{{seed}}.bam
intervals:
  fixture_regions: ${{data}}/intervals/fixture.bed
"""

_SAMPLE_BLOCK = """\
      {sample}:
        confident_bed: ${{source}}/{sample}.bed
        truth_vcf: ${{source}}/{sample}.truth.vcf.gz
        source_alignment: ${{source}}/{sample}.src.bam
        noinconsistent_bed: ${{source}}/{sample}.noinc.bed
"""


@pytest.fixture()
def machine(tmp_path: Path) -> MachineConfig:
    src = tmp_path / "src"
    data = tmp_path / "data"
    (data / "intervals").mkdir(parents=True)
    src.mkdir()
    (src / "ref.fa").write_text("x\n")
    (data / "ref.repeats.parquet").write_text("x\n")
    (data / "intervals" / "fixture.bed").write_text("chr1\t0\t10\n")
    for sample in SAMPLES:
        for suffix in ("bed", "truth.vcf.gz", "src.bam", "noinc.bed"):
            (src / f"{sample}.{suffix}").write_text("x\n")

    config = tmp_path / "machine.yaml"
    config.write_text(
        _TEMPLATE.format(
            root=tmp_path,
            samples="".join(_SAMPLE_BLOCK.format(sample=s) for s in SAMPLES),
        )
    )
    return load_machine_config(config)
