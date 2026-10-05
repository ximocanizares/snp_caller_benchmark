"""An unchanged rerun of a population runner reuses every stage.

A stage is reused when its fingerprint matches, and the fingerprint measures
its inputs by size and mtime. So an input the runner writes itself -- a
partition BED, a gVCF list, a sample map -- must be left alone when its bytes
are the same, or the stage that reads it is made again on every invocation:
GLnexus after every DeepVariant run, and with a single_bed partition every
DeepVariant and GATK stage. And a run started from somewhere inside the study
must fingerprint the same paths a run from its root does.

The callers are stubbed as in test_pop_run_provenance.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from conftest import FakePodman
from snp_pipeline.population import load_population_config
from test_pop_run_provenance import (
    CALLERS,
    MODULES,
    _install_fake_callers,
    _run,
    _write_population_config,
)

# Each case: the caller, and the GATK or DeepVariant partitioning and joint
# calling it runs with where they depart from the fixture's.
CASES = {
    "freebayes": ("freebayes", {}),
    "gatk_by_chrom_combine": ("gatk", {}),
    "gatk_single_bed_combine": ("gatk", {"gatk_strategy": "single_bed"}),
    "gatk_single_bed_genomicsdb": (
        "gatk",
        {"gatk_strategy": "single_bed", "gatk_joint_calling": "genomicsdb"},
    ),
    "deepvariant_glnexus_single_bed": ("deepvariant_glnexus", {}),
    "deepvariant_glnexus_by_chrom": (
        "deepvariant_glnexus",
        {"deepvariant_strategy": "chromosome_from_bed"},
    ),
    "join_per_sample": ("join_per_sample", {}),
}
GATK_LABELS = {
    ("combine_gvcfs", "chromosome_from_bed"): "gatk_combinegvcfs_by_chrom",
    ("combine_gvcfs", "single_bed"): "gatk_combinegvcfs_single_bed",
    ("genomicsdb", "single_bed"): "gatk_genomicsdb_single_bed",
}


def _config(
    tmp_path: Path,
    *,
    gatk_strategy: str = "chromosome_from_bed",
    gatk_joint_calling: str = "combine_gvcfs",
    deepvariant_strategy: str = "single_bed",
) -> Path:
    path = _write_population_config(tmp_path)
    text = path.read_text(encoding="utf-8")
    gatk = text.index("  gatk:\n")
    deepvariant = text.index("  deepvariant_glnexus:\n")
    join = text.index("  join_per_sample:\n")
    gatk_block = (
        text[gatk:deepvariant]
        .replace("strategy: chromosome_from_bed", f"strategy: {gatk_strategy}")
        .replace("joint_calling: combine_gvcfs", f"joint_calling: {gatk_joint_calling}")
        .replace(
            "label: gatk_combinegvcfs_by_chrom",
            f"label: {GATK_LABELS[(gatk_joint_calling, gatk_strategy)]}",
        )
    )
    deepvariant_block = text[deepvariant:join].replace(
        "strategy: single_bed", f"strategy: {deepvariant_strategy}"
    )
    path.write_text(text[:gatk] + gatk_block + deepvariant_block + text[join:], encoding="utf-8")
    return path


def _fingerprints(output_dir: Path) -> dict[str, str]:
    """Each stage's fingerprint, by the output it describes.

    Not the run manifest's, which is written afresh by every run and says so.
    """
    return {
        path.relative_to(output_dir).as_posix(): json.loads(path.read_text())["fingerprint"]
        for path in sorted(output_dir.rglob("*.fingerprint.json"))
        if path.name != "run_manifest.json.fingerprint.json"
    }


@pytest.mark.parametrize("case", sorted(CASES))
def test_an_unchanged_rerun_reuses_every_stage(
    case: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    caller, options = CASES[case]
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_config(tmp_path, **options), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    executed = _install_fake_callers(monkeypatch, MODULES[caller])
    _run(caller, config, output_dir)
    assert executed, "no stage ran; this test is watching nothing"
    first = _fingerprints(output_dir)

    executed.clear()
    _run(caller, config, output_dir)

    assert executed == [], "an unchanged rerun made stages again"
    assert _fingerprints(output_dir) == first


@pytest.mark.parametrize("caller", CALLERS)
def test_a_run_from_inside_the_study_fingerprints_what_a_run_from_its_root_does(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Started from a subdirectory, with the configuration named relative to it
    as a shell there would name it: the same fingerprints, so nothing is made
    again, and no recorded path names the subdirectory."""
    _config(tmp_path)
    monkeypatch.chdir(tmp_path)
    config = load_population_config(Path("ibs.yaml"), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    executed = _install_fake_callers(monkeypatch, MODULES[caller])
    _run(caller, config, output_dir)
    from_root = _fingerprints(output_dir)

    subdirectory = tmp_path / "sub"
    subdirectory.mkdir()
    monkeypatch.chdir(subdirectory)
    config = load_population_config(Path("../ibs.yaml"), project_root=tmp_path)
    executed.clear()
    _run(caller, config, output_dir)

    assert executed == []
    assert _fingerprints(output_dir) == from_root
    for sidecar in output_dir.rglob("*.fingerprint.json"):
        payload = json.loads(sidecar.read_text())["payload"]
        paths = [entry["path"] for entry in payload.get("inputs", [])]
        assert not any(path.startswith(("sub/", "../")) for path in paths), (sidecar, paths)
