"""The toolkit's shell helpers work on the study they are called from.

`build_coverage_crams.sh`, the three `export_*` scripts and
`prepare_giab_regional_coverage_crams.sh` used to `cd` into the toolkit before
doing anything, so since the repositories split they read and wrote the
toolkit's tree; the trio export also exported one study's three samples, and
the regional preparation named that study's files as literal paths. Here each
runs from a temporary study, with `uv` (and, for the regional preparation,
`samtools`) replaced by stubs that record how they were called. The stub `uv`
runs `uv run --frozen python ...` with the real interpreter, so the steps that
read the machine configuration really do. Nothing needs data, podman or a
study: it passes on an empty tree.
"""

from __future__ import annotations

import json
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

# Enough of samtools for the regional preparation: a header whose SM is the
# alignment's file name up to its first dot, a bedcov of 30x for an input and
# 10x for anything written here, and the files a pipeline would leave.
STUB_SAMTOOLS = """#!/usr/bin/env bash
printf '%s\\n' "$*" >> "$SAMTOOLS_ARGS_LOG"
command="$1"
shift
case "$command" in
  view)
    if [[ " $* " == *" -H "* ]]; then
      name="$(basename "${@: -1}")"
      printf '@RG\\tID:1\\tSM:%s\\n' "${name%%.*}"
      exit 0
    fi
    output=""
    while [[ $# -gt 0 ]]; do
      if [[ "$1" == -o ]]; then output="$2"; shift 2; else shift; fi
    done
    if [[ -n "$output" ]]; then
      cat > /dev/null
      printf 'cram\\n' > "$output"
    fi
    ;;
  index)
    printf 'crai\\n' > "${@: -1}.crai"
    ;;
  quickcheck)
    ;;
  bedcov)
    if [[ "${@: -1}" == *.tmp.cram ]]; then
      printf 'chr1\\t0\\t100\\t1000\\n'
    else
      printf 'chr1\\t0\\t100\\t3000\\n'
    fi
    ;;
esac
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
    for name, body in (("uv", STUB_UV), ("samtools", STUB_SAMTOOLS)):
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
            "GIAB_COVERAGE_LOG_DIR",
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
    assert call["args"] == ["run", "--frozen", "python", "-m", "snp_pipeline.coverage", "--help"]
    _assert_runs_in_the_study_with_this_toolkit(call, study)
    assert "--target-coverage" in completed.stdout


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


# -- prepare_giab_regional_coverage_crams.sh ----------------------------------------------------------


def test_the_regional_plan_comes_from_the_machine_configuration(study: Path) -> None:
    completed, _, samtools = _run(
        "prepare_giab_regional_coverage_crams.sh",
        study,
        "--dataset", "family", "--output-dir", "derived/regional",
        "--coverage", "30", "--seed", "42", "--seed", "43", "--check-only",
    )

    assert completed.returncode == 0, completed.stderr
    plans = [line.split("PLAN ", 1)[1] for line in completed.stdout.splitlines() if " PLAN " in line]
    # Every sample the dataset declares, in its order, under the output given.
    assert plans == [
        f"missing {sample} 30x seed{seed} -> derived/regional/{sample}/{sample}.30x.seed{seed}.regions.cram"
        for sample in ("KID", "MUM")
        for seed in (42, 43)
    ]
    # The headers it checked are the configured alignments'.
    assert samtools == ["view -H inputs/KID.bam", "view -H inputs/MUM.bam"]
    # The log is beside the outputs, in the study.
    assert (study / "derived" / "regional" / "prepare_giab_regional_coverage_crams.log").is_file()
    assert not (study / "derived" / "regional" / "KID").exists()


def test_the_regional_crams_keep_only_the_configured_regions(study: Path) -> None:
    completed, _, samtools = _run(
        "prepare_giab_regional_coverage_crams.sh",
        study,
        "--dataset", "family", "--output-dir", "derived/regional", "--sample-id", "MUM",
        "--regions-field", "wide_bed", "--coverage", "10", "--seed", "42",
    )

    assert completed.returncode == 0, completed.stderr + completed.stdout
    # Only the reads inside the configured BED are kept (`-L`), sampled to
    # 10x of the 30x the stub measures over that BED.
    (extract,) = [line for line in samtools if line.startswith("view -@") and " -L " in line]
    assert extract.split() == [
        "view", "-@", "2", "-T", "inputs/ref.fa", "-L", "inputs/MUM.wide.bed",
        "-h", "-s", "42.333333333333", "inputs/MUM.bam",
    ]
    output = study / "derived" / "regional" / "MUM"
    record = json.loads((output / "MUM.10x.seed42.regions.coverage.json").read_text())
    assert record["input_bam"] == "inputs/MUM.bam"
    assert record["regions_bed"] == "inputs/MUM.wide.bed"
    assert record["reference_fasta"] == "inputs/ref.fa"
    assert record["regional_only"] is True
    assert record["source_coverage"] == 30.0
    assert record["achieved_coverage"] == 10.0
    assert (output / "MUM.10x.seed42.regions.cram").is_file()
    assert (output / "MUM.10x.seed42.regions.cram.crai").is_file()
    assert not (study / "derived" / "regional" / "KID").exists()


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (("--output-dir", "o", "--coverage", "30", "--seed", "42"), "--dataset is required"),
        (("--dataset", "family", "--coverage", "30", "--seed", "42"), "--output-dir is required"),
        (("--dataset", "family", "--output-dir", "o", "--seed", "42"), "--coverage"),
        (("--dataset", "family", "--output-dir", "o", "--coverage", "30"), "--seed"),
        (
            ("--dataset", "family", "--output-dir", "o", "--coverage", "30", "--seed", "42",
             "--sample-id", "HG002"),
            "MACHINE_CONFIG_SAMPLE_UNKNOWN",
        ),
        (
            ("--dataset", "family", "--output-dir", "o", "--coverage", "30", "--seed", "42",
             "--regions-field", "no_such_bed"),
            "has no no_such_bed",
        ),
    ],
    ids=["no dataset", "no output", "no coverage", "no seed", "unknown sample", "no such field"],
)
def test_the_regional_preparation_refuses_what_it_cannot_resolve(
    args: tuple[str, ...], message: str, study: Path
) -> None:
    completed, _, samtools = _run("prepare_giab_regional_coverage_crams.sh", study, *args)

    assert completed.returncode != 0
    assert message in completed.stderr
    assert samtools == []
    assert not (study / "o").exists()
