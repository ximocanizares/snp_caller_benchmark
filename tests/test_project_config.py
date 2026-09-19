from __future__ import annotations

import os
from pathlib import Path

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import (
    CONFIG_ENV_VAR,
    load_machine_config,
    resolve_config_path,
)

MINIMAL = """
machine:
  id: test-box
roots:
  source: {source}
  data: {data}
  results: {results}
references:
  grch38:
    fasta: ${{source}}/ref.fa
    repeat_catalog: ${{data}}/ref.repeats.parquet
datasets:
  giab_trio:
    reference: grch38
    samples:
      HG002:
        confident_bed: ${{source}}/HG002.bed
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.bam
"""


def _write(tmp_path: Path) -> Path:
    for name in ("ref.fa", "HG002.bed"):
        (tmp_path / name).write_text("x\n")
    (tmp_path / "ref.repeats.parquet").write_text("x\n")
    config = tmp_path / "machine.local.yaml"
    config.write_text(
        MINIMAL.format(source=tmp_path, data=tmp_path, results=tmp_path / "out")
    )
    return config


def test_roots_expand_inside_paths(tmp_path: Path) -> None:
    config = load_machine_config(_write(tmp_path))

    assert config.reference("grch38").fasta == tmp_path / "ref.fa"
    assert config.reference("grch38").repeat_catalog == tmp_path / "ref.repeats.parquet"
    assert config.results_root == tmp_path / "out"


def test_fai_defaults_beside_the_fasta(tmp_path: Path) -> None:
    """Declaring it separately is an invitation to let the two drift apart."""
    config = load_machine_config(_write(tmp_path))

    assert config.reference("grch38").fai == tmp_path / "ref.fa.fai"


def test_templates_are_filled_by_name(tmp_path: Path) -> None:
    config = load_machine_config(_write(tmp_path))

    path = config.dataset("giab_trio").template(
        "coverage_alignment", sample="HG002", label="30x"
    )

    assert path == tmp_path / "coverage" / "HG002" / "HG002.30x.bam"


def test_declared_input_that_is_absent_is_refused(tmp_path: Path) -> None:
    """A run that names data it does not have should say so at load time, not
    three hours into a caller execution."""
    config = load_machine_config(_write(tmp_path))
    (tmp_path / "HG002.bed").unlink()

    with pytest.raises(InputValidationError) as raised:
        config.require_existing()

    assert raised.value.code == "MACHINE_CONFIG_INPUT_MISSING"
    assert "HG002.bed" in str(raised.value)


def test_unknown_reference_names_what_is_available(tmp_path: Path) -> None:
    config = load_machine_config(_write(tmp_path))

    with pytest.raises(InputValidationError) as raised:
        config.reference("nope")

    assert "grch38" in str(raised.value)


def test_missing_config_is_an_explicit_error_not_a_default(tmp_path: Path, monkeypatch) -> None:
    """Silently falling back to a built-in layout is how one machine's paths
    end up running on another."""
    monkeypatch.delenv(CONFIG_ENV_VAR, raising=False)
    monkeypatch.chdir(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        resolve_config_path()

    assert raised.value.code == "MACHINE_CONFIG_MISSING"
    assert CONFIG_ENV_VAR in str(raised.value)


def test_env_var_wins_over_the_conventional_location(tmp_path: Path, monkeypatch) -> None:
    config = _write(tmp_path)
    monkeypatch.setenv(CONFIG_ENV_VAR, str(config))

    assert resolve_config_path() == config


def test_interval_checksum_mismatch_is_reported(tmp_path: Path) -> None:
    """A region file whose checksum stops matching is a different experiment,
    not a corrected one, and a run over it is not comparable to what came
    before."""
    from snp_pipeline.project_config import verify_intervals

    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t100\n")
    manifest = tmp_path / "intervals.manifest.yaml"
    manifest.write_text(
        "intervals:\n  regions:\n    sha256: "
        "0000000000000000000000000000000000000000000000000000000000000000\n"
        "    intervals: 1\n    bases: 100\n    contigs: 1\n"
    )

    with pytest.raises(InputValidationError) as raised:
        verify_intervals({"regions": bed}, manifest_path=manifest)

    assert raised.value.code == "INTERVAL_CHECKSUM_MISMATCH"
    assert "regions" in str(raised.value)


def test_interval_absent_from_the_manifest_is_allowed(tmp_path: Path) -> None:
    """A machine may point at region files this project has not pinned; only
    the pinned ones are checked."""
    from snp_pipeline.project_config import verify_intervals

    bed = tmp_path / "scratch.bed"
    bed.write_text("chr1\t0\t10\n")
    manifest = tmp_path / "intervals.manifest.yaml"
    manifest.write_text("intervals: {}\n")

    verify_intervals({"scratch": bed}, manifest_path=manifest)


def test_results_root_is_cached_and_overridable(tmp_path: Path, monkeypatch) -> None:
    """Module-level defaults are evaluated at import, long before a CLI has
    parsed --config, so the root has to be resolvable lazily and cheap to ask
    for repeatedly."""
    from snp_pipeline import project_config

    config = _write(tmp_path)
    monkeypatch.setenv(CONFIG_ENV_VAR, str(config))
    project_config.reset_cache()

    assert project_config.results_root() == tmp_path / "out"
    assert project_config.results_root("ibs", "tables") == tmp_path / "out" / "ibs" / "tables"

    project_config.reset_cache()


def test_no_module_reads_the_configuration_at_import(tmp_path: Path) -> None:
    """A module-level `results_root()` call makes the whole package unusable on
    a machine that has not configured itself yet — including a fresh clone
    running its tests, where it surfaces at collection, far from its cause.

    Checked in a subprocess: importing every module in-process would leave the
    rest of the suite looking at reloaded modules.
    """
    import subprocess
    import sys

    project_root = Path(__file__).resolve().parents[1]
    probe = """
import importlib, pkgutil, sys
import snp_pipeline
from snp_pipeline.errors import InputValidationError

failures = []
for module in pkgutil.walk_packages(snp_pipeline.__path__, "snp_pipeline."):
    try:
        importlib.import_module(module.name)
    except InputValidationError as exc:
        if str(getattr(exc, "code", "")).startswith("MACHINE_CONFIG"):
            failures.append(module.name)
    except Exception:
        pass
print(",".join(failures))
"""
    result = subprocess.run(
        [sys.executable, "-c", probe],
        capture_output=True,
        text=True,
        cwd=tmp_path,
        env={
            "PATH": os.environ.get("PATH", ""),
            "PYTHONPATH": str(project_root / "src"),
            CONFIG_ENV_VAR: str(tmp_path / "absent.yaml"),
        },
        timeout=120,
    )

    offenders = [n for n in result.stdout.strip().split(",") if n]
    assert offenders == [], f"modules that read configuration at import: {offenders}"
