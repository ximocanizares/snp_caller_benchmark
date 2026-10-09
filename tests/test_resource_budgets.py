"""The resource budget must reach the processes it is a budget for.

Every caller resolver computes `memory_per_job_gb`, validates it and records it
in the run manifest. Until 2026-09-19 none of it reached the tools: GLnexus
sizes its cache from total system memory when not told otherwise, and several
copies each believing they own the machine is a reliable OOM whose kill lands
mid-write, so the artifact is truncated and the failure looks intermittent.

These tests run the shell entry points with stub tools on PATH and assert the
argv those tools actually received. An earlier version of this file grepped the
source for flag names instead, and passed while every GLnexus stage aborted on
an unbound variable before reaching the command it was asserting about.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]
BUDGET_MODULES = (
    "pop_gatk",
    "pop_freebayes",
    "pop_deepvariant_glnexus",
    "pop_pop_var_caller",
)

_STUB = """#!/usr/bin/env bash
printf '%s\\n' "$0 $*" >> "$ARGV_LOG"
exit 0
"""


def _stub_tools(tmp_path: Path, *names: str) -> Path:
    """A PATH of recording no-ops, so the script runs end to end."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    for name in names:
        stub = bin_dir / name
        stub.write_text(_STUB)
        stub.chmod(0o755)
    return bin_dir


def test_glnexus_is_given_the_memory_budget_it_was_allocated(tmp_path: Path) -> None:
    bin_dir = _stub_tools(tmp_path, "glnexus_cli", "bcftools", "bgzip", "tabix")
    argv_log = tmp_path / "argv.log"
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t0\t10\n")
    gvcfs = tmp_path / "gvcfs.list"
    gvcfs.write_text("")

    result = subprocess.run(
        [
            "bash",
            str(PROJECT_ROOT / "scripts/run_glnexus.sh"),
            "--config", "DeepVariantWGS",
            "--bed", str(bed),
            "--list", str(gvcfs),
            "--output-bcf", str(tmp_path / "out.bcf"),
            "--output-vcf", str(tmp_path / "out.vcf.gz"),
            "--threads", "2",
            "--mem-gbytes", "6",
        ],
        capture_output=True,
        text=True,
        env={
            **os.environ,
            "PATH": f"{bin_dir}:{os.environ['PATH']}",
            "ARGV_LOG": str(argv_log),
            # Run the pipeline directly rather than through `podman exec`.
            "SNP_PIPELINE_IN_CONTAINER": "1",
        },
        timeout=120,
    )

    assert result.returncode == 0, result.stderr
    invocation = next(
        line for line in argv_log.read_text().splitlines() if "glnexus_cli" in line
    )
    assert "--mem-gbytes 6" in invocation, invocation


def test_glnexus_forwards_the_budget_through_the_container_hand_off() -> None:
    """The script re-creates its function inside the container and hands over
    each variable by name. A variable missing from that list is unbound under
    `set -u`, and the stage dies before running anything."""
    script = (PROJECT_ROOT / "scripts/run_glnexus.sh").read_text(encoding="utf-8")
    hand_off = next(line for line in script.splitlines() if "run_pipeline\"" in line)

    for name in ("config", "bed", "list", "output_bcf", "output_vcf", "threads", "mem_gbytes"):
        assert f"{name}=$(printf" in hand_off, f"{name} is not forwarded into the container"


@pytest.mark.parametrize("configured,expected", [(6.0, "6"), (1.5, "1"), (0.5, "1")])
def test_a_fractional_budget_never_becomes_zero(configured: float, expected: str) -> None:
    """`--mem-gbytes 0` is rejected by GLnexus, and `--memory=0g` means
    *unlimited* to podman — the very defect this change exists to remove. A
    budget below one gigabyte floors at one rather than truncating to nothing.
    """
    from snp_pipeline.pop_deepvariant_glnexus import whole_gigabytes

    assert whole_gigabytes(configured) == expected


@pytest.mark.parametrize("module_name", BUDGET_MODULES)
def test_total_budget_default_is_not_what_was_requested(module_name: str) -> None:
    """A ceiling that defaults to the request can never be exceeded, so the
    guard it protects never fires unless someone sets it by hand."""
    source = (PROJECT_ROOT / f"src/snp_pipeline/{module_name}.py").read_text()

    assert 'runtime.get("max_memory_gb", jobs * memory_per_job_gb)' not in source
    assert 'runtime.get("max_total_threads", jobs * threads_per_job)' not in source


def test_explicit_configuration_is_not_second_guessed(tmp_path: Path) -> None:
    """An operator who writes a ceiling may know something /proc cannot tell
    us, and checking it against this host would make behaviour depend on
    whichever machine ran the code."""
    from snp_pipeline.resources import resolve_memory_ceiling_gb

    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemTotal:       16000000 kB\n")

    assert resolve_memory_ceiling_gb(configured=512.0, meminfo_path=meminfo) == 512.0


def test_ceiling_is_a_fraction_of_the_machine(tmp_path: Path) -> None:
    from snp_pipeline.resources import machine_memory_gb, resolve_memory_ceiling_gb

    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemFree: 100 kB\nMemTotal:       16777216 kB\n")

    assert machine_memory_gb(meminfo) == pytest.approx(16.0)
    assert resolve_memory_ceiling_gb(meminfo_path=meminfo) == pytest.approx(12.8)


def test_sysconf_answers_where_proc_meminfo_does_not(tmp_path: Path) -> None:
    """macOS and several container images have no /proc/meminfo. Falling
    straight to a small constant there would refuse runs that fit."""
    from snp_pipeline.resources import machine_memory_gb

    assert machine_memory_gb(tmp_path / "absent") is not None


def test_an_unknowable_machine_is_not_assumed_to_be_small(
    tmp_path: Path, monkeypatch
) -> None:
    """A host whose memory cannot be read at all is not evidence of a small
    host. Refusing a 256 GB machine for want of a reading would break runs
    that worked, so an unknowable ceiling is no ceiling."""
    from snp_pipeline import resources

    def refuse(_name):
        raise OSError("no sysconf here")

    monkeypatch.setattr(resources.os, "sysconf", refuse)

    assert resources.machine_memory_gb(tmp_path / "absent") is None
    assert resources.resolve_memory_ceiling_gb(
        meminfo_path=tmp_path / "absent"
    ) == float("inf")


def test_explicit_configuration_still_wins(tmp_path: Path) -> None:
    from snp_pipeline.resources import resolve_memory_ceiling_gb

    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemTotal:       16777216 kB\n")

    assert resolve_memory_ceiling_gb(configured=7.5, meminfo_path=meminfo) == 7.5


def test_the_container_is_only_capped_when_the_operator_set_a_budget() -> None:
    """`memory_per_job_gb` defaults to 1, which DeepVariant cannot run in.

    Turning an unset default into a hard container limit would trade a rare
    host OOM for a certain one inside the container — the same symptom, moved,
    and now deterministic. A cap is applied only where someone chose a number.
    """
    from snp_pipeline.pop_deepvariant_glnexus import (
        DeepVariantGlnexusBudget,
        _stage_environment,
    )

    unset = DeepVariantGlnexusBudget(
        jobs=1, threads_per_job=1, max_total_threads=4,
        memory_per_job_gb=1.0, max_memory_gb=12.0,
        memory_was_configured=False,
    )
    chosen = DeepVariantGlnexusBudget(
        jobs=1, threads_per_job=2, max_total_threads=4,
        memory_per_job_gb=12.0, max_memory_gb=24.0,
        memory_was_configured=True,
    )

    assert "DEEPVARIANT_MEMORY_GB" not in _stage_environment(unset)
    assert _stage_environment(chosen)["DEEPVARIANT_MEMORY_GB"] == "12"
    # Threads are always safe to cap: the value is what the tool is told to use.
    assert _stage_environment(unset)["DEEPVARIANT_CPUS"] == "1"


# --- What a run record says about the machine it ran on ---------------------------

CPUINFO = """processor\t: 0
vendor_id\t: AuthenticAMD
model name\t: AMD EPYC 7302 16-Core Processor
cpu MHz\t\t: 3000.000

processor\t: 1
model name\t: AMD EPYC 7302 16-Core Processor
"""


def test_the_host_block_names_the_machine(tmp_path: Path, monkeypatch) -> None:
    from snp_pipeline import resources

    cpuinfo = tmp_path / "cpuinfo"
    cpuinfo.write_text(CPUINFO, encoding="utf-8")
    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemTotal:       131072000 kB\n", encoding="utf-8")
    monkeypatch.setattr(resources.socket, "gethostname", lambda: "analysis-server")
    monkeypatch.setattr(resources.os, "cpu_count", lambda: 32)
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")

    host = resources.host_description(cpuinfo_path=cpuinfo, meminfo_path=meminfo)

    assert host == {
        "hostname": "analysis-server",
        "in_container": True,
        "cpu_model": "AMD EPYC 7302 16-Core Processor",
        "logical_cpus": 32,
        "memory_gb": round(131072000 / (1024 * 1024), 3),
    }


def test_what_cannot_be_read_is_null_never_a_guess(tmp_path: Path, monkeypatch) -> None:
    from snp_pipeline import resources

    no_model = tmp_path / "cpuinfo"
    no_model.write_text("processor\t: 0\nvendor_id\t: unknown\n", encoding="utf-8")
    monkeypatch.setattr(resources.socket, "gethostname", lambda: "")
    monkeypatch.setattr(resources.os, "cpu_count", lambda: None)
    monkeypatch.setattr(resources, "machine_memory_gb", lambda meminfo_path=None: None)
    monkeypatch.delenv("SNP_PIPELINE_IN_CONTAINER", raising=False)

    for cpuinfo in (no_model, tmp_path / "absent"):
        assert resources.host_description(cpuinfo_path=cpuinfo) == {
            "hostname": None,
            "in_container": False,
            "cpu_model": None,
            "logical_cpus": None,
            "memory_gb": None,
        }


@pytest.mark.parametrize(
    "value", [1, 2.5, 1e-3, 128],
)
def test_an_amount_of_memory_is_a_finite_positive_number(value: object) -> None:
    from snp_pipeline.resources import is_memory_gb

    assert is_memory_gb(value)


@pytest.mark.parametrize(
    "value", [0, -1, True, False, None, "8", float("nan"), float("inf"), float("-inf")],
)
def test_what_is_not_an_amount_of_memory(value: object) -> None:
    from snp_pipeline.resources import is_memory_gb

    assert not is_memory_gb(value)


def test_a_thread_count_is_a_whole_positive_number() -> None:
    from snp_pipeline.resources import is_thread_count

    assert is_thread_count(1) and is_thread_count(32)
    for value in (0, -2, 2.0, True, None, "4", float("nan")):
        assert not is_thread_count(value), value
