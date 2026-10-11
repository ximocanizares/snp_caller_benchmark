"""What run_pop_var_caller.sh's run-pipeline mode hands pvc, and what it leaves.

The wrapper is run as it runs inside the container (SNP_PIPELINE_IN_CONTAINER=1),
against a checkout whose target/release/pvc is a stand-in that records each
invocation and writes what the real stage would: a psp, a parameters file, a
VCF. So the test reads the exact pvc command lines, and the restriction of the
VCF to the regions is checked on a real VCF, with the real bcftools.
"""

from __future__ import annotations

import gzip
import os
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest

from conftest import required_tool
from snp_pipeline.toolkit_scripts import caller_wrapper

# Writes what each stage writes, from the arguments it is given, and records them.
FAKE_PVC = r"""#!/usr/bin/env bash
set -euo pipefail
n=$(ls "$PVC_LOG_DIR" | grep -vc rayon || true)
printf '%s\0' "$@" > "$PVC_LOG_DIR/$n"
printf '%s' "${RAYON_NUM_THREADS:-unset}" > "$PVC_LOG_DIR/$n.rayon"
if [[ -n "${PVC_FAIL:-}" && "$1" == "$PVC_FAIL" ]]; then
  echo "pvc $1 failed" >&2
  exit 3
fi
value() { local key="$1"; shift; while [[ $# -gt 0 ]]; do [[ "$1" == "$key" ]] && { echo "$2"; return; }; shift; done; }
case "$1" in
  generate-psps) echo psp > "$(value --output-dir "$@")/S1.psp" ;;
  estimate-parameters) echo parameters > "$(value --output "$@")" ;;
  call-from-psps) bgzip -c "$PVC_VCF" > "$(value --output "$@")" ;;
esac
"""

# ctgA:6 and ctgB:15 start inside the regions; ctgA:5 is a deletion that
# starts before ctgA's region and reaches into it; the rest lie outside.
CALLS = """##fileformat=VCFv4.2
##contig=<ID=ctgA,length=1000>
##contig=<ID=ctgB,length=2000>
##contig=<ID=ctgC,length=3000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
ctgA\t4\t.\tA\tC\t50\tPASS\t.
ctgA\t5\t.\tAGTC\tA\t50\tPASS\t.
ctgA\t6\t.\tG\tT\t50\tPASS\t.
ctgB\t15\t.\tC\tG\t50\tPASS\t.
ctgB\t25\t.\tT\tA\t50\tPASS\t.
ctgC\t5\t.\tA\tG\t50\tPASS\t.
"""
REGIONS = "track name=x\nctgB\t10\t20\nctgA\t5\t9\nctgB\t30\t40\n"
FAI = "ctgA\t1000\t6\t60\t61\nctgB\t2000\t1100\t60\t61\nctgC\t3000\t3200\t60\t61\n"


@pytest.fixture(autouse=True)
def _bgzip_and_bcftools() -> None:
    required_tool("bgzip")
    required_tool("bcftools")


def _checkout(tmp_path: Path, *, built: bool = True) -> Path:
    checkout = tmp_path / "checkout"
    release = checkout / "target" / "release"
    release.mkdir(parents=True)
    if built:
        pvc = release / "pvc"
        pvc.write_text(FAKE_PVC)
        pvc.chmod(0o755)
    return checkout


def _run(
    tmp_path: Path,
    *args: str,
    built: bool = True,
    fail: str | None = None,
    calls: str = CALLS,
    before: Callable[[], None] | None = None,
) -> tuple[subprocess.CompletedProcess, list[list[str]]]:
    checkout = _checkout(tmp_path, built=built)
    log_dir = tmp_path / "pvc_calls"
    log_dir.mkdir()
    calls_vcf = tmp_path / "calls.vcf"
    calls_vcf.write_text(calls)
    if before is not None:
        before()
    env = {
        **os.environ,
        "PVC_LOG_DIR": str(log_dir),
        "PVC_VCF": str(calls_vcf),
        "SNP_PIPELINE_IN_CONTAINER": "1",
        "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR": str(checkout),
    }
    if fail is not None:
        env["PVC_FAIL"] = fail
    outcome = subprocess.run(
        [str(caller_wrapper("pop_var_caller").path), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=tmp_path,
        check=False,
    )
    calls = [
        (log_dir / name).read_text().split("\0")[:-1]
        for name in sorted((n for n in os.listdir(log_dir) if n.isdigit()), key=int)
    ]
    return outcome, calls


def _rayon_threads(tmp_path: Path) -> list[str]:
    log_dir = tmp_path / "pvc_calls"
    names = sorted((n for n in os.listdir(log_dir) if n.endswith(".rayon")), key=lambda n: int(n.split(".")[0]))
    return [(log_dir / name).read_text() for name in names]


def _reference(tmp_path: Path) -> str:
    reference = tmp_path / "ref.fa"
    reference.write_text(">ctgA\nA\n")
    Path(f"{reference}.fai").write_text(FAI)
    return str(reference)


def _pipeline_args(tmp_path: Path, *extra: str) -> list[str]:
    return [
        "run-pipeline",
        "--reference", _reference(tmp_path),
        "--catalog", "/w/ref.repeats.parquet",
        "--alignment", "/w/s.cram",
        "--work-dir", str(tmp_path / "out" / "intermediate"),
        "--output-vcf", str(tmp_path / "out" / "raw.vcf.gz"),
        "--threads", "6",
        *extra,
    ]


def _regions(tmp_path: Path) -> str:
    regions = tmp_path / "regions.bed"
    regions.write_text(REGIONS)
    return str(regions)


def _records(vcf: Path) -> list[tuple[str, ...]]:
    with gzip.open(vcf, "rt") as handle:
        return [tuple(line.split("\t")[:2]) for line in handle if not line.startswith("#")]


def test_run_pipeline_walks_the_regions_contigs_whole_fits_calls_and_restricts(
    tmp_path: Path,
) -> None:
    work = tmp_path / "out" / "intermediate"
    reference = str(tmp_path / "ref.fa")

    outcome, calls = _run(
        tmp_path, *_pipeline_args(tmp_path, "--fit", "--regions", _regions(tmp_path))
    )

    assert outcome.returncode == 0, outcome.stderr
    common = ["--reference", reference, "--catalog", "/w/ref.repeats.parquet"]
    assert calls == [
        ["generate-psps", *common, "--alignment", "/w/s.cram", "--output-dir", f"{work}/psp",
         "--regions", f"{work}/walk_regions.bed", "--force"],
        ["estimate-parameters", *common, "--psp", f"{work}/psp",
         "--output", f"{work}/parameters.toml", "--force",
         "--str-param-estimates-at-once", "6"],
        ["call-from-psps", *common, "--psp", f"{work}/psp",
         "--output", f"{work}/call.vcf.gz",
         "--parameters", f"{work}/parameters.toml", "--threads", "6"],
    ]
    # The contigs the regions name, whole, in the reference's order.
    assert (work / "walk_regions.bed").read_text() == "ctgA\t0\t1000\nctgB\t0\t2000\n"
    # The records whose POS lies inside a region; not the deletion that starts
    # before ctgA's region and reaches into it.
    assert _records(tmp_path / "out" / "raw.vcf.gz") == [("ctgA", "6"), ("ctgB", "15")]
    # The unrestricted VCF is not kept; the psp and the fit are.
    assert not (work / "call.vcf.gz").exists()
    assert (work / "psp" / "S1.psp").is_file()
    assert (work / "parameters.toml").is_file()
    timings = (work / "stage_timings.tsv").read_text().splitlines()
    assert [line.split("\t")[0] for line in timings] == [
        "stage", "generate-psps", "estimate-parameters", "call-from-psps", "restrict-to-regions",
    ]
    assert all(line.split("\t")[2] == "0" for line in timings[1:])


def test_walk_and_fit_arguments_go_to_their_stages_and_the_rest_to_the_call(
    tmp_path: Path,
) -> None:
    outcome, calls = _run(
        tmp_path,
        *_pipeline_args(
            tmp_path,
            "--fit",
            "--walk-arg", "--max-reads-per-position", "--walk-arg", "500",
            "--fit-arg", "--skip-contamination",
            "--min-site-quality", "0",
        ),
    )

    assert outcome.returncode == 0, outcome.stderr
    walk, fit, call = calls
    assert walk[-2:] == ["--max-reads-per-position", "500"]
    assert fit[-3:] == ["--skip-contamination", "--str-param-estimates-at-once", "6"]
    assert call[-2:] == ["--min-site-quality", "0"]
    assert "--skip-contamination" not in walk + call
    assert "--max-reads-per-position" not in fit + call
    assert "--min-site-quality" not in walk + fit


def test_a_parameters_file_is_called_with_and_nothing_is_fitted(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--parameters", "/w/fit.toml"))

    assert outcome.returncode == 0, outcome.stderr
    assert [call[0] for call in calls] == ["generate-psps", "call-from-psps"]
    call = calls[-1]
    assert call[call.index("--parameters") + 1] == "/w/fit.toml"
    assert "--defaults" not in call


def test_defaults_are_called_with_and_nothing_is_fitted(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults"))

    assert outcome.returncode == 0, outcome.stderr
    assert [call[0] for call in calls] == ["generate-psps", "call-from-psps"]
    assert "--defaults" in calls[-1] and "--parameters" not in calls[-1]


def test_without_regions_every_contig_is_walked_and_nothing_restricted(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults"))

    assert outcome.returncode == 0, outcome.stderr
    assert all("--regions" not in call for call in calls)
    call = calls[-1]
    assert call[call.index("--output") + 1] == str(tmp_path / "out" / "intermediate" / "call.vcf.gz")
    # The call's VCF, whole, is the run's.
    assert len(_records(tmp_path / "out" / "raw.vcf.gz")) == 6
    assert not (tmp_path / "out" / "intermediate" / "call.vcf.gz").exists()


@pytest.mark.parametrize(
    "modes", [(), ("--fit", "--defaults"), ("--fit", "--parameters", "/w/p.toml")]
)
def test_exactly_one_source_of_the_models_numbers_is_required(
    tmp_path: Path, modes: tuple[str, ...]
) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, *modes))

    assert outcome.returncode == 2
    assert calls == []
    assert "exactly one of --fit, --parameters <file> and --defaults" in outcome.stderr


def test_fit_arguments_without_a_fit_are_refused(tmp_path: Path) -> None:
    outcome, calls = _run(
        tmp_path, *_pipeline_args(tmp_path, "--defaults", "--fit-arg", "--skip-contamination")
    )

    assert outcome.returncode == 2
    assert calls == []
    assert "--fit-arg" in outcome.stderr


@pytest.mark.parametrize(
    "missing", ["--reference", "--catalog", "--alignment", "--work-dir", "--output-vcf"]
)
def test_a_missing_required_option_runs_nothing(tmp_path: Path, missing: str) -> None:
    args = _pipeline_args(tmp_path, "--fit")
    at = args.index(missing)
    del args[at : at + 2]

    outcome, calls = _run(tmp_path, *args)

    assert outcome.returncode == 2
    assert calls == []
    assert missing in outcome.stderr


@pytest.mark.parametrize(
    "retired",
    [("--pileup-arg", "--no-baq"), ("--pileup-over-contigs",), ("--psp", "/w/s.psp"),
     ("--psp-dir", "/w/psp")],
)
def test_an_option_of_the_retired_command_line_is_refused(
    tmp_path: Path, retired: tuple[str, ...]
) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--fit", *retired))

    assert outcome.returncode == 2
    assert calls == []
    assert retired[0] in outcome.stderr and "--walk-arg" in outcome.stderr


def test_a_failing_stage_stops_the_run_with_its_code(tmp_path: Path) -> None:
    outcome, calls = _run(
        tmp_path, *_pipeline_args(tmp_path, "--fit"), fail="estimate-parameters"
    )

    assert outcome.returncode == 3
    assert [call[0] for call in calls] == ["generate-psps", "estimate-parameters"]
    assert "stage estimate-parameters failed" in outcome.stderr
    timings = (tmp_path / "out" / "intermediate" / "stage_timings.tsv").read_text()
    assert timings.splitlines()[-1].split("\t")[::2] == ["estimate-parameters", "3"]


def test_discard_psp_removes_the_psp_once_the_call_is_made(tmp_path: Path) -> None:
    outcome, _ = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults", "--discard-psp"))

    assert outcome.returncode == 0, outcome.stderr
    assert list((tmp_path / "out" / "intermediate" / "psp").iterdir()) == []
    assert (tmp_path / "out" / "raw.vcf.gz").is_file()


def test_a_checkout_without_a_built_pvc_is_refused_naming_the_build(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults"), built=False)

    assert outcome.returncode != 0
    assert calls == []
    assert "No pvc binary" in outcome.stderr
    assert "cargo build --release" in outcome.stderr


def test_raw_mode_hands_every_argument_to_pvc(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, "inspect-psp", "--psp", "/w/s.psp", "--regions", "/w/r.bed")

    assert outcome.returncode == 0, outcome.stderr
    assert calls == [["inspect-psp", "--psp", "/w/s.psp", "--regions", "/w/r.bed"]]


def test_every_stage_is_held_to_the_run_s_threads(tmp_path: Path) -> None:
    """estimate-parameters has no --threads: its pool, rayon's, is sized by
    RAYON_NUM_THREADS, as every stage's is."""
    outcome, _ = _run(tmp_path, *_pipeline_args(tmp_path, "--fit"))

    assert outcome.returncode == 0, outcome.stderr
    assert _rayon_threads(tmp_path) == ["6", "6", "6"]


def test_records_at_a_region_s_last_base_are_kept_and_one_past_it_dropped(
    tmp_path: Path,
) -> None:
    """ctgB 10 20 is 0-based half-open: 1-based POS 11 to 20."""
    calls = CALLS.replace(
        "ctgB\t15\t.\tC\tG\t50\tPASS\t.\n",
        "ctgB\t10\t.\tC\tG\t50\tPASS\t.\n"
        "ctgB\t11\t.\tC\tG\t50\tPASS\t.\n"
        "ctgB\t20\t.\tC\tG\t50\tPASS\t.\n"
        "ctgB\t21\t.\tC\tG\t50\tPASS\t.\n",
    )

    outcome, _ = _run(
        tmp_path, *_pipeline_args(tmp_path, "--defaults", "--regions", _regions(tmp_path)),
        calls=calls,
    )

    assert outcome.returncode == 0, outcome.stderr
    assert _records(tmp_path / "out" / "raw.vcf.gz") == [
        ("ctgA", "6"), ("ctgB", "11"), ("ctgB", "20"),
    ]


def test_the_walk_bed_is_built_from_the_declared_index(tmp_path: Path) -> None:
    """--fai names an index away from the FASTA; <fasta>.fai is not read."""
    elsewhere = tmp_path / "indexes" / "ref.fai"
    elsewhere.parent.mkdir()
    elsewhere.write_text("ctgA\t700\t6\t60\t61\nctgB\t800\t1100\t60\t61\n")
    args = _pipeline_args(tmp_path, "--defaults", "--regions", _regions(tmp_path),
                          "--fai", str(elsewhere))
    Path(f"{tmp_path / 'ref.fa'}.fai").unlink()

    outcome, _ = _run(tmp_path, *args)

    assert outcome.returncode == 0, outcome.stderr
    work = tmp_path / "out" / "intermediate"
    assert (work / "walk_regions.bed").read_text() == "ctgA\t0\t700\nctgB\t0\t800\n"


def test_regions_on_no_contig_of_the_index_are_refused_before_the_walk(tmp_path: Path) -> None:
    regions = tmp_path / "elsewhere.bed"
    regions.write_text("ctgZ\t0\t10\n")

    outcome, calls = _run(
        tmp_path, *_pipeline_args(tmp_path, "--defaults", "--regions", str(regions))
    )

    assert outcome.returncode == 2
    assert calls == []
    assert "no contig of" in outcome.stderr


@pytest.mark.parametrize("option", ["--walk-arg", "--fit-arg", "--threads", "--fai"])
def test_an_option_without_its_value_is_refused(tmp_path: Path, option: str) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--fit"), option)

    assert outcome.returncode == 2
    assert calls == []
    assert f"{option} takes a value" in outcome.stderr


@pytest.mark.parametrize("joined", ["--walk-arg=--max-reads-per-position", "--fit-arg=--x"])
def test_a_pass_through_joined_with_equals_is_refused(tmp_path: Path, joined: str) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--fit", joined))

    assert outcome.returncode == 2
    assert calls == []
    assert "next word" in outcome.stderr


@pytest.mark.parametrize("value", ["7", "0", "two"])
def test_a_fit_wider_than_the_run_s_threads_is_refused(tmp_path: Path, value: str) -> None:
    outcome, calls = _run(
        tmp_path,
        *_pipeline_args(
            tmp_path, "--fit", "--fit-arg", "--str-param-estimates-at-once", "--fit-arg", value
        ),
    )

    assert outcome.returncode == 2
    assert calls == []
    assert "--str-param-estimates-at-once" in outcome.stderr


def test_a_fit_that_sets_its_strata_at_once_is_passed_them_alone(tmp_path: Path) -> None:
    outcome, calls = _run(
        tmp_path,
        *_pipeline_args(
            tmp_path, "--fit", "--fit-arg", "--str-param-estimates-at-once", "--fit-arg", "2"
        ),
    )

    assert outcome.returncode == 0, outcome.stderr
    fit = calls[1]
    assert fit.count("--str-param-estimates-at-once") == 1
    assert fit[-2:] == ["--str-param-estimates-at-once", "2"]


def test_what_killed_walks_and_calls_left_is_removed_and_nothing_else(tmp_path: Path) -> None:
    psp = tmp_path / "out" / "intermediate" / "psp"
    work = tmp_path / "out" / "intermediate"
    leftovers = [psp / "S1.psp.123.partial", psp / "S2.psp.9.partial",
                 work / "call.vcf.gz.tmp", work / "call.vcf.gz.paralog-spill.tmp"]
    kept = [psp / "S1.psp.partial", psp / "notes.partial", psp / "S1.psp.12a.partial"]

    def leave_them() -> None:
        psp.mkdir(parents=True)
        for path in (*leftovers, *kept):
            path.write_text("left\n")

    outcome, _ = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults"), before=leave_them)

    assert outcome.returncode == 0, outcome.stderr
    assert [path for path in leftovers if path.exists()] == []
    assert all(path.exists() for path in kept)


def test_a_missing_binary_still_records_the_stage_that_could_not_run(tmp_path: Path) -> None:
    outcome, _ = _run(tmp_path, *_pipeline_args(tmp_path, "--defaults"), built=False)

    assert outcome.returncode == 1
    timings = (tmp_path / "out" / "intermediate" / "stage_timings.tsv").read_text().splitlines()
    assert [line.split("\t")[::2] for line in timings] == [
        ["stage", "exit_code"], ["generate-psps", "1"],
    ]
