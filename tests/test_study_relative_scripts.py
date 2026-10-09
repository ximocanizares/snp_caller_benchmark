"""The toolkit's shell helpers work on the study they are called from.

`build_coverage_crams.sh` and the three `export_*` scripts used to `cd` into
the toolkit before doing anything, so since the repositories split they read
and wrote the toolkit's tree; the trio export also exported one study's three
samples. Here each runs from a temporary study, with `uv` replaced by a stub
that records how it was called. The stub `uv`
runs `uv run --frozen python ...` with the real interpreter, so the steps that
read the machine configuration really do. Nothing needs data, podman or a
study: it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

TOOLKIT = Path(__file__).resolve().parents[1]
SCRIPTS = TOOLKIT / "scripts"

STUB_UV = """#!/usr/bin/env bash
{
  printf 'CWD=%s\\n' "$PWD"
  printf 'PYTHONPATH=%s\\n' "${PYTHONPATH:-}"
  printf 'GIAB_SAMPLE_ID=%s\\n' "${GIAB_SAMPLE_ID:-}"
  for arg in "$@"; do
    printf '%s\\n' "$arg"
  done
  printf 'END-OF-INVOCATION\\n'
} >> "$UV_ARGS_LOG"
if [[ "$1" == run ]]; then
  shift
  [[ "${1:-}" == --frozen ]] && shift
  if [[ "${1:-}" == python ]]; then
    shift
    exec "$REAL_PYTHON" "$@"
  fi
fi
exit 0
"""

MACHINE = """machine:
  id: study-relative
roots:
  source: inputs
  data: derived
  results: outputs
references:
  ref:
    fasta: ${source}/ref.fa
datasets:
  family:
    reference: ref
    samples:
      KID:
        confident_bed: ${source}/KID.bed
        source_alignment: ${source}/KID.bam
        wide_bed: ${source}/KID.wide.bed
      MUM:
        confident_bed: ${source}/MUM.bed
        source_alignment: ${source}/MUM.bam
        wide_bed: ${source}/MUM.wide.bed
"""


@pytest.fixture()
def study(tmp_path: Path) -> Path:
    root = tmp_path / "study"
    (root / "config").mkdir(parents=True)
    (root / "config" / "machine.local.yaml").write_text(MACHINE, encoding="utf-8")
    inputs = root / "inputs"
    inputs.mkdir()
    for name in ("ref.fa", "ref.fa.fai"):
        (inputs / name).write_text("x\n", encoding="utf-8")
    for sample in ("KID", "MUM"):
        for name in (f"{sample}.bam", f"{sample}.bam.bai", f"{sample}.bed", f"{sample}.wide.bed"):
            (inputs / name).write_text("x\n", encoding="utf-8")
    return root


def _run(script: str, study: Path, *args: str, **environment: str):
    tmp = study.parent
    bin_dir = tmp / "bin"
    bin_dir.mkdir(exist_ok=True)
    for name, body in (("uv", STUB_UV),):
        stub = bin_dir / name
        stub.write_text(body, encoding="utf-8")
        stub.chmod(0o755)
    uv_log = tmp / "uv.args"
    samtools_log = tmp / "samtools.args"
    uv_log.write_text("", encoding="utf-8")
    samtools_log.write_text("", encoding="utf-8")
    env = {
        name: value
        for name, value in os.environ.items()
        if name
        not in {
            "PYTHONPATH",
            "SNP_PIPELINE_CONFIG",
            "GIAB_SAMPLE_ID",
            "GIAB_TRIO_BENCHMARK_ROOT",
        }
    }
    env.update(
        {
            "PATH": f"{bin_dir}{os.pathsep}{env.get('PATH', '')}",
            "UV_ARGS_LOG": str(uv_log),
            "SAMTOOLS_ARGS_LOG": str(samtools_log),
            "REAL_PYTHON": sys.executable,
            **environment,
        }
    )
    completed = subprocess.run(
        [shutil.which("bash") or "bash", str(SCRIPTS / script), *args],
        cwd=study,
        env=env,
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    # Each invocation is three `KEY=value` lines, then its arguments.
    invocations: list[dict] = []
    lines: list[str] = []
    for line in uv_log.read_text(encoding="utf-8").splitlines():
        if line != "END-OF-INVOCATION":
            lines.append(line)
            continue
        call: dict = dict(entry.split("=", 1) for entry in lines[:3])
        call["args"] = lines[3:]
        invocations.append(call)
        lines = []
    return completed, invocations, samtools_log.read_text(encoding="utf-8").splitlines()


def _exports(invocations: list[dict]) -> list[dict]:
    return [call for call in invocations if call["args"][2:5] == ["marimo", "export", "html"]]


def _option(args: list[str], name: str) -> str:
    return args[args.index(name) + 1]


def _assert_runs_in_the_study_with_this_toolkit(call: dict, study: Path) -> None:
    assert Path(call["CWD"]).resolve() == study.resolve()
    # The Python half is this checkout's, not whatever the study's environment
    # imports: a worktree's script runs its own modules.
    assert call["PYTHONPATH"].split(os.pathsep)[0] == str(TOOLKIT / "src")


# -- build_coverage_crams.sh ------------------------------------------------------------------


def test_build_coverage_crams_runs_the_module_in_the_study(study: Path) -> None:
    completed, invocations, _ = _run("build_coverage_crams.sh", study, "--help")

    assert completed.returncode == 0, completed.stderr
    (call,) = invocations
    assert call["args"] == [
        "run", "--frozen", "python", "-m", "snp_pipeline.coverage_single_pass", "--help",
    ]
    _assert_runs_in_the_study_with_this_toolkit(call, study)
    assert "--source-alignment" in completed.stdout


# -- export_dashboard.sh / export_contig_dashboard.sh -----------------------------------------------


@pytest.mark.parametrize(
    ("script", "notebook", "default"),
    [
        ("export_dashboard.sh", "trio_dashboard.py", "outputs/trio_benchmark/trio_dashboard.html"),
        (
            "export_contig_dashboard.sh",
            "contig_compatibility_dashboard.py",
            "outputs/contig_compatibility_dashboard.html",
        ),
    ],
)
def test_a_single_page_export_writes_under_the_configured_results_root(
    script: str, notebook: str, default: str, study: Path
) -> None:
    completed, invocations, _ = _run(script, study)

    assert completed.returncode == 0, completed.stderr
    (export,) = _exports(invocations)
    _assert_runs_in_the_study_with_this_toolkit(export, study)
    # The results root is the machine configuration's (`outputs` here), not
    # `results/` of whichever tree the script sits in.
    assert _option(export["args"], "--output") == default
    assert (study / default).parent.is_dir()
    assert export["args"][-1] == str(TOOLKIT / "marimo" / notebook)


@pytest.mark.parametrize("script", ["export_dashboard.sh", "export_contig_dashboard.sh"])
def test_a_relative_output_is_the_callers(script: str, study: Path) -> None:
    completed, invocations, _ = _run(script, study, "pages/page.html")

    assert completed.returncode == 0, completed.stderr
    (export,) = _exports(invocations)
    assert _option(export["args"], "--output") == "pages/page.html"
    assert (study / "pages").is_dir()


@pytest.mark.parametrize("script", ["export_dashboard.sh", "export_contig_dashboard.sh"])
def test_without_a_configuration_the_default_output_is_refused(script: str, study: Path) -> None:
    (study / "config" / "machine.local.yaml").unlink()

    completed, invocations, _ = _run(script, study)

    assert completed.returncode != 0
    assert "MACHINE_CONFIG_MISSING" in completed.stderr
    assert _exports(invocations) == []


# -- export_trio_dashboards.sh ------------------------------------------------------------------


def _pages(invocations: list[dict]) -> list[tuple[str, str, str]]:
    return [
        (call["GIAB_SAMPLE_ID"], _option(call["args"], "--output"), Path(call["args"][-1]).name)
        for call in _exports(invocations)
    ]


def test_the_trio_export_takes_its_samples_from_the_configured_dataset(study: Path) -> None:
    completed, invocations, _ = _run("export_trio_dashboards.sh", study, "--dataset", "family")

    assert completed.returncode == 0, completed.stderr
    exports = "outputs/trio_benchmark/exports"
    assert _pages(invocations) == [
        ("KID", f"{exports}/KID.html", "trio_dashboard.py"),
        ("MUM", f"{exports}/MUM.html", "trio_dashboard.py"),
        ("", f"{exports}/trio_summary.html", "trio_summary_dashboard.py"),
        ("", f"{exports}/repeatability.html", "repeatability_dashboard.py"),
    ]
    for call in _exports(invocations):
        _assert_runs_in_the_study_with_this_toolkit(call, study)
        assert Path(call["args"][-1]).parent == TOOLKIT / "marimo"


def test_the_trio_export_takes_samples_named_on_the_command_line(study: Path) -> None:
    completed, invocations, _ = _run(
        "export_trio_dashboards.sh", study, "--sample", "S9", "--sample", "S1", "pages"
    )

    assert completed.returncode == 0, completed.stderr
    assert [page[:2] for page in _pages(invocations)[:2]] == [
        ("S9", "pages/S9.html"),
        ("S1", "pages/S1.html"),
    ]
    assert len(_pages(invocations)) == 4


@pytest.mark.parametrize(
    ("args", "message"),
    [
        ((), "No sample to export"),
        (("--sample", "S1", "--dataset", "family"), "not both"),
        (("--dataset", "no_such_dataset"), "MACHINE_CONFIG_DATASET_UNKNOWN"),
    ],
    ids=["no samples", "both", "unknown dataset"],
)
def test_the_trio_export_refuses_without_a_sample_set(
    args: tuple[str, ...], message: str, study: Path
) -> None:
    completed, invocations, _ = _run("export_trio_dashboards.sh", study, *args)

    assert completed.returncode != 0
    assert message in completed.stderr
    assert _exports(invocations) == []
