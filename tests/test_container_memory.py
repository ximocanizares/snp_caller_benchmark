"""A stage's memory, from inside the container its work runs in.

A population runner runs on the host and hands each caller stage to a wrapper
that execs it into the development container -- or, for DeepVariant, starts a
container of its own. The processes it used to sample were the host's: the
wrapper and the podman client, whose memory is not the caller's. Two figures
replace it:

* the **caller memory** (`max_rss_mb`, the runtime tables' `peak_rss_mb`):
  the larger of the peak resident memory of the largest program the stage
  ran (`ru_maxrss`, exact however short the stage, written by
  `snp_pipeline.measure_command` around the tool inside the container) and
  the most anonymous memory (`anon` in memory.stat) the container held at a
  sample, taken at least every second, which counts programs running at once;
  `memory_source` says which;
* the **ceiling** (`memory_ceiling_mb`): memory.peak, everything the cgroup
  was charged at its highest, file cache included. For the development
  container the cache earlier stages left is reclaimed (memory.reclaim) and
  the peak reset, by a write through its own descriptor (Linux 6.12 or
  later), before the stage, so it is the stage's alone.

A figure that cannot be read is recorded as not measured, with the reason,
never as zero and never as the podman client's figure.

The unit tests replace the cgroup with regular files, which can neither
reclaim nor reset a peak per descriptor; that, and what the kernel charges,
is checked only by the last tests, which need podman, a cgroup v2 host with
memory delegated, and a built image (`SNP_PIPELINE_TEST_IMAGE`) run with this
checkout mounted; without them they are skipped.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

import pytest

from snp_pipeline import population, process_telemetry
from snp_pipeline.process_telemetry import (
    ANON_SOURCE,
    CEILING_SOURCE,
    CEILING_WITH_PRIOR_CACHE_SOURCE,
    RU_MAXRSS_BOUND_SOURCE,
    RU_MAXRSS_SOURCE,
    SAMPLED_CEILING_SOURCE,
    ContainerMemory,
    ContainerMemoryNotMeasured,
)

MIB = 2**20


def _cgroup(directory: Path, *, anon_mib: float, peak_mib: float) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "memory.stat").write_text(
        f"anon {int(anon_mib * MIB)}\nfile {200 * MIB}\nkernel 1024\n", encoding="ascii"
    )
    (directory / "memory.peak").write_text(f"{int(peak_mib * MIB)}\n", encoding="ascii")
    (directory / "memory.current").write_text(f"{int(peak_mib * MIB)}\n", encoding="ascii")
    (directory / "memory.reclaim").write_text("", encoding="ascii")
    return directory


# --- Reading the cgroup ---------------------------------------------------------------


def test_a_peak_is_read_in_mib() -> None:
    assert process_telemetry.parse_memory_peak_mb(b"314572800\n") == 300.0


@pytest.mark.parametrize("raw", [b"", b"max\n", b"-1\n", b"12 34\n"])
def test_a_peak_that_is_not_a_byte_count_is_refused(raw: bytes) -> None:
    with pytest.raises(ValueError):
        process_telemetry.parse_memory_peak_mb(raw)


def test_the_caller_memory_is_the_anon_line_not_the_file_cache() -> None:
    stat = "file 524288000\nanon 104857600\nanon_thp 0\n"

    assert process_telemetry.parse_memory_stat_anon_mb(stat) == 100.0


@pytest.mark.parametrize("stat", ["", "file 1\n", "anon x\n", "anon_thp 5\n"])
def test_a_memory_stat_without_an_anon_count_is_refused(stat: str) -> None:
    with pytest.raises(ValueError):
        process_telemetry.parse_memory_stat_anon_mb(stat)


def test_the_cgroup_is_found_under_the_cgroup_root(tmp_path: Path) -> None:
    path = "/user.slice/user-1000.slice/user@1000.service/user.slice/libpod-ab.scope"

    assert process_telemetry.container_cgroup_dir(path, root=tmp_path) == (
        tmp_path / "user.slice/user-1000.slice/user@1000.service/user.slice/libpod-ab.scope"
    )


@pytest.mark.parametrize("path", ["", "relative/libpod-ab.scope", "/a/../b"])
def test_a_cgroup_path_podman_did_not_give_is_refused(path: str, tmp_path: Path) -> None:
    with pytest.raises(ContainerMemoryNotMeasured):
        process_telemetry.container_cgroup_dir(path, root=tmp_path)


def test_a_missing_cgroup_is_not_measured_and_says_where_it_looked(tmp_path: Path) -> None:
    absent = tmp_path / "libpod-0123.scope"

    with pytest.raises(ContainerMemoryNotMeasured) as raised:
        ContainerMemory(absent, reset_peak=True)

    assert str(absent / "memory.stat") in str(raised.value)


def test_the_cache_earlier_stages_left_is_reclaimed_before_the_peak_is_reset(
    tmp_path: Path,
) -> None:
    """Only file pages (swappiness=0), as much as the container holds.

    It shows that the reclaim is asked for, not that it comes before the reset
    or empties anything: only the image test of a stage after a large read
    (test_a_file_a_caller_reads_counts_in_the_ceiling_not_in_its_memory) can.

    memory.peak is a regular file here, which a reset write cannot empty: it
    holds "0" so the reset leaves it readable, and its value is not checked."""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=1, peak_mib=600)
    (cgroup / "memory.peak").write_text("0\n", encoding="ascii")

    memory = ContainerMemory(cgroup, reset_peak=True)
    memory.finish()

    assert (cgroup / "memory.reclaim").read_text(encoding="ascii") == (
        f"{600 * MIB} swappiness=0"
    )
    assert memory.ceiling_source == CEILING_SOURCE


def test_a_ceiling_whose_cache_could_not_be_reclaimed_says_it_may_hold_it(
    tmp_path: Path,
) -> None:
    """Still measured -- the peak is reset all the same -- but from a start
    that may include file cache earlier stages left. (memory.peak holds "0",
    as in the test before, and its value is not checked.)"""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=1, peak_mib=600)
    (cgroup / "memory.peak").write_text("0\n", encoding="ascii")
    (cgroup / "memory.reclaim").unlink()

    memory = ContainerMemory(cgroup, reset_peak=True)
    memory.finish()

    assert memory.ceiling_mb is not None
    assert memory.ceiling_source == CEILING_WITH_PRIOR_CACHE_SOURCE
    assert memory.ceiling_note is not None and "memory.reclaim" in memory.ceiling_note


def test_a_container_the_stage_starts_is_not_reclaimed(tmp_path: Path) -> None:
    """It is new: there is no earlier cache in it."""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=1, peak_mib=1)

    ContainerMemory(cgroup, reset_peak=False).finish()

    assert (cgroup / "memory.reclaim").read_text(encoding="ascii") == ""


def test_a_ceiling_below_a_usage_seen_during_the_stage_was_reset_by_another(
    tmp_path: Path,
) -> None:
    """A reset through any descriptor moves the peak every other descriptor
    reads down to the usage at that moment: a stage that reached 200 MiB and
    freed them reads about 1 MiB once another stage resets the peak. The
    cgroup's usage sampled during the stage was 200, which its peak cannot be
    below: such a ceiling is not measured.

    memory.peak is a regular file here, which the reset write leaves holding
    "0": the reset another stage did."""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=1, peak_mib=1)
    (cgroup / "memory.peak").write_text("0\n", encoding="ascii")
    memory = ContainerMemory(cgroup, reset_peak=True)
    (cgroup / "memory.current").write_text(f"{200 * MIB}\n", encoding="ascii")
    memory.sample()
    (cgroup / "memory.current").write_text(f"{1 * MIB}\n", encoding="ascii")
    memory.sample()

    memory.finish()

    assert memory.ceiling_mb is None
    assert memory.ceiling_source == "not_measured"
    assert memory.ceiling_reason is not None and "reset by a concurrent stage" in memory.ceiling_reason


def test_the_caller_memory_is_the_highest_sample(tmp_path: Path) -> None:
    cgroup = _cgroup(tmp_path / "scope", anon_mib=10, peak_mib=900)
    memory = ContainerMemory(cgroup, reset_peak=False)

    for anon in (10, 70, 40):
        _cgroup(cgroup, anon_mib=anon, peak_mib=900)
        memory.sample()
    memory.finish()

    assert memory.anon_mb == 70.0
    assert memory.anon_source == ANON_SOURCE


def test_a_started_containers_ceiling_is_the_last_peak_read_while_it_ran(
    tmp_path: Path,
) -> None:
    """A container the stage starts is gone when it ends; its peak only grows."""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=10, peak_mib=100)
    memory = ContainerMemory(cgroup, reset_peak=False)
    memory.sample()
    _cgroup(cgroup, anon_mib=10, peak_mib=600)
    memory.sample()
    shutil.rmtree(cgroup)  # the container exited with the stage
    memory.sample()
    memory.finish()

    assert memory.ceiling_mb == 600.0
    assert memory.ceiling_source == SAMPLED_CEILING_SOURCE
    assert memory.anon_mb == 10.0


@pytest.mark.skipif(os.geteuid() == 0, reason="root opens a read-only file for writing")
def test_a_peak_that_cannot_be_reset_leaves_the_ceiling_unmeasured_not_the_caller_memory(
    tmp_path: Path,
) -> None:
    """Before Linux 6.12 memory.peak cannot be reset: it would carry an earlier
    stage's peak into this one. The anon samples need no reset."""
    cgroup = _cgroup(tmp_path / "scope", anon_mib=42, peak_mib=900)
    (cgroup / "memory.peak").chmod(0o444)

    memory = ContainerMemory(cgroup, reset_peak=True)
    memory.sample()
    memory.sample()
    memory.finish()

    assert memory.ceiling_mb is None
    assert memory.ceiling_source == "not_measured"
    assert memory.ceiling_reason is not None and "6.12" in memory.ceiling_reason
    assert memory.anon_mb == 42.0


def test_a_stage_that_ends_before_any_sample_has_no_caller_memory(tmp_path: Path) -> None:
    memory = ContainerMemory(_cgroup(tmp_path / "scope", anon_mib=1, peak_mib=1), reset_peak=False)

    memory.finish()

    assert memory.anon_mb is None
    assert memory.anon_source == "not_measured"
    assert memory.anon_reason is not None


def test_a_single_sample_is_no_caller_memory(tmp_path: Path) -> None:
    """The first sample is taken as the stage starts, before its program has
    allocated anything: alone, it is not the stage's memory."""
    memory = ContainerMemory(_cgroup(tmp_path / "scope", anon_mib=0.1, peak_mib=1), reset_peak=False)

    memory.sample()
    memory.finish()

    assert memory.anon_mb is None
    assert memory.anon_source == "not_measured"
    assert memory.anon_reason is not None


# --- What a stage records -----------------------------------------------------------


def _run_stage(
    tmp_path: Path, script: str, **container: object
) -> population.PopCommandTelemetryResult:
    return population.run_command_with_resource_telemetry(
        [sys.executable, "-c", script],
        cwd=tmp_path,
        stdout_path=tmp_path / "logs" / "stage.stdout.log",
        stderr_path=tmp_path / "logs" / "stage.stderr.log",
        resource_usage_path=tmp_path / "logs" / "stage.resource_usage.jsonl",
        sampling_interval_seconds=0.05,
        **container,  # type: ignore[arg-type]
    )


def _usage_lines(tmp_path: Path) -> list[dict[str, object]]:
    path = tmp_path / "logs" / "stage.resource_usage.jsonl"
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


class _FakeMemory:
    """Stands in for ContainerMemory: a caller memory per sample, a ceiling."""

    def __init__(self, samples: list[float], ceiling: float, events: list[str]) -> None:
        self.samples = list(samples)
        self.events = events
        self.anon_mb: float | None = None
        self.ceiling_mb: float | None = None
        self._ceiling = ceiling
        self.anon_reason = None
        self.ceiling_reason = None
        self.ceiling_note = None
        self.anon_source = ANON_SOURCE
        self.ceiling_source = CEILING_SOURCE

    def sample(self) -> float:
        value = self.samples.pop(0) if self.samples else 1.0
        self.anon_mb = max(self.anon_mb or 0.0, value)
        return value

    def finish(self) -> None:
        if self.ceiling_mb is None:
            self.events.append("finish")
        self.ceiling_mb = self._ceiling


def _write_report(*lines: str) -> str:
    """A stage that writes, where it is asked to, the report GNU time would:
    one %M line per command, after a status line for one that failed."""
    text = "".join(f"{line}\n" for line in lines)
    return (
        "import os, time; time.sleep(0.4); "
        f"open(os.environ['SNP_PIPELINE_MEMORY_REPORT'], 'a').write({text!r})"
    )


def _write_json_report(**fields: object) -> str:
    """The report snp_pipeline.measure_command writes, in DeepVariant's container."""
    return (
        "import json, os, time; time.sleep(0.4); "
        f"open(os.environ['SNP_PIPELINE_MEMORY_REPORT'], 'w').write(json.dumps({fields!r}))"
    )


def test_a_container_stage_records_both_figures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    events: list[str] = []

    def attach(container: str, *, reset_peak: bool) -> _FakeMemory:
        events.append(f"attach:{container}:{reset_peak}")
        return _FakeMemory([5.0, 80.0, 20.0], 512.0, events)

    monkeypatch.setattr(population, "attach_container_memory", attach)
    monkeypatch.setattr(population, "_read_process_tree_usage", lambda pid: (999.0, {pid: 1.0}))

    result = _run_stage(tmp_path, _write_report(str(300 * 1024)), container="scenario-7")

    # Attached, and its peak reset, before the stage started; finished after.
    assert events == ["attach:scenario-7:True", "finish"]
    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    # The program's own peak, 300 MiB, beats the 80 MiB the samples saw.
    assert metadata["max_rss_mb"] == 300.0
    assert metadata["memory_source"] == RU_MAXRSS_SOURCE
    assert metadata["memory_ru_maxrss_mb"] == 300.0
    assert metadata["memory_anon_sampled_mb"] == 80.0
    assert metadata["memory_ceiling_mb"] == 512.0
    assert metadata["memory_ceiling_source"] == CEILING_SOURCE
    assert metadata["memory_container"] == "scenario-7"
    lines = _usage_lines(tmp_path)
    assert lines[-1]["caller_memory_mb"] == 300.0
    assert lines[-1]["memory_ceiling_mb"] == 512.0
    # Every sample carries the container's anon, none the podman client's.
    assert all(line.get("rss_mb") is None for line in lines)
    assert [line["anon_mb"] for line in lines[:3]] == [5.0, 80.0, 20.0]


def test_programs_running_at_once_are_counted_by_the_samples(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """ru_maxrss is the largest single program; several at once add up."""
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([5.0, 80.0, 20.0], 512.0, []),
    )

    result = _run_stage(tmp_path, _write_report(str(10 * 1024)), container="scenario-7")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == 80.0
    assert metadata["memory_source"] == ANON_SOURCE
    assert metadata["memory_ru_maxrss_mb"] == 10.0


def test_the_report_is_asked_for_beside_the_stages_logs_relative_to_the_study(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The container's working directory is the study root, at /workspace."""
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([], 1.0, []),
    )
    seen = tmp_path / "seen"

    _run_stage(
        tmp_path,
        f"import os; open({str(seen)!r}, 'w').write(os.environ['SNP_PIPELINE_MEMORY_REPORT'])",
        container="scenario-7",
    )

    assert seen.read_text(encoding="utf-8") == "logs/stage.memory"


def test_a_report_left_by_an_earlier_run_is_not_read_as_this_stages(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([7.0], 1.0, []),
    )
    stale = tmp_path / "logs" / "stage.memory"
    stale.parent.mkdir(parents=True)
    stale.write_text("9999999\n", encoding="utf-8")

    result = _run_stage(tmp_path, "pass", container="scenario-7")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["memory_ru_maxrss_mb"] is None
    assert metadata["max_rss_mb"] == 7.0
    assert "logs/stage.memory" in str(metadata["memory_ru_maxrss_not_measured_reason"])


@pytest.mark.parametrize(
    ("lines", "mib"),
    [
        ((str(64 * 1024),), 64.0),
        # A failed command: GNU time writes its status, then the figure.
        (("Command exited with non-zero status 3", str(40 * 1024)), 40.0),
        (("Command terminated by signal 9", str(12 * 1024)), 12.0),
        # run-pipeline: two pvc steps, one line each; the larger counts.
        ((str(30 * 1024), str(70 * 1024)), 70.0),
    ],
)
def test_the_gnu_time_report_gives_the_largest_programs_peak(
    lines: tuple[str, ...], mib: float, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([1.0, 1.0], 900.0, []),
    )

    result = _run_stage(tmp_path, _write_report(*lines), container="scenario-7")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["memory_ru_maxrss_mb"] == mib
    assert metadata["max_rss_mb"] == mib


def test_a_report_with_no_figure_is_not_measured(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([1.0, 3.0], 900.0, []),
    )

    result = _run_stage(
        tmp_path, _write_report("Command terminated by signal 9"), container="scenario-7"
    )

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["memory_ru_maxrss_mb"] is None
    assert metadata["max_rss_mb"] == 3.0


def test_a_figure_at_the_python_wrappers_floor_is_an_upper_bound(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """DeepVariant's report comes from a Python wrapper, whose own peak a
    program inherits: a figure not above that floor only bounds the program's."""
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([1.0, 2.0], 900.0, []),
    )

    result = _run_stage(
        tmp_path,
        _write_json_report(ru_maxrss_kib=15000, wrapper_floor_kib=15200),
        container_cidfile=None,
        container="scenario-7",
    )

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == round(15000 / 1024, 3)
    assert metadata["memory_source"] == RU_MAXRSS_BOUND_SOURCE


def test_a_figure_above_the_python_wrappers_floor_is_the_programs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([1.0, 2.0], 900.0, []),
    )

    result = _run_stage(
        tmp_path,
        _write_json_report(ru_maxrss_kib=1500 * 1024, wrapper_floor_kib=15200),
        container="scenario-7",
    )

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == 1500.0
    assert metadata["memory_source"] == RU_MAXRSS_SOURCE


def test_a_stage_running_beside_others_in_its_container_has_no_ceiling(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Parallel walks or partitions in one container: the cgroup's peak and
    anonymous memory are theirs together, and resetting the peak or reclaiming
    the cache would disturb theirs. The caller memory is its own program's."""

    def never(container: str, *, reset_peak: bool) -> _FakeMemory:
        raise AssertionError("a stage beside others touched the container's cgroup")

    monkeypatch.setattr(population, "attach_container_memory", never)

    result = _run_stage(
        tmp_path, _write_report(str(50 * 1024)), container="scenario-7", concurrent_stages=True
    )

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == 50.0
    assert metadata["memory_source"] == RU_MAXRSS_SOURCE
    assert metadata["memory_anon_sampled_mb"] is None
    assert metadata["memory_ceiling_mb"] is None
    assert metadata["memory_ceiling_source"] == "not_measured"
    assert "at the same time" in str(metadata["memory_ceiling_not_measured_reason"])


def test_a_ceiling_a_little_below_the_programs_resident_memory_is_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A program's resident set counts pages of shared files (the interpreter,
    its libraries) that another cgroup was charged for, so its peak can exceed
    the cgroup's: 309 MiB against 305 for a 300 MiB Python caller, alone in
    its container. That is no reset."""
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([1.0, 2.0], 305.3, []),
    )

    result = _run_stage(tmp_path, _write_report(str(int(309.0 * 1024))), container="scenario-7")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["memory_ceiling_mb"] == 305.3
    assert metadata["memory_ceiling_source"] == CEILING_SOURCE


def test_a_container_stage_is_sampled_at_least_every_second(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A run config may sample its stages every minute; a caller's memory
    would then be one reading at its start."""
    monkeypatch.setattr(
        population, "attach_container_memory",
        lambda container, *, reset_peak: _FakeMemory([], 1.0, []),
    )

    result = population.run_command_with_resource_telemetry(
        [sys.executable, "-c", "import time; time.sleep(2.5)"],
        cwd=tmp_path,
        stdout_path=tmp_path / "o",
        stderr_path=tmp_path / "e",
        resource_usage_path=tmp_path / "u.jsonl",
        sampling_interval_seconds=60.0,
        container="scenario-7",
    )

    assert result.telemetry.sampling_interval_seconds == 1.0
    assert result.telemetry.resource_samples_count >= 3


def test_a_container_stage_whose_memory_cannot_be_read_records_none_and_why(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Not zero, and not the process tree's figure, which is the client's."""

    def unmeasurable(container: str, *, reset_peak: bool) -> _FakeMemory:
        raise ContainerMemoryNotMeasured(f"no cgroup for {container}")

    monkeypatch.setattr(population, "attach_container_memory", unmeasurable)
    monkeypatch.setattr(population, "_read_process_tree_usage", lambda pid: (999.0, {pid: 1.0}))

    result = _run_stage(tmp_path, "pass", container="scenario-7")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    for figure, source, reason in (
        ("max_rss_mb", "memory_source", "memory_not_measured_reason"),
        ("memory_ceiling_mb", "memory_ceiling_source", "memory_ceiling_not_measured_reason"),
    ):
        assert metadata[figure] is None
        assert metadata[source] == "not_measured"
        assert "no cgroup for scenario-7" in str(metadata[reason])
    lines = _usage_lines(tmp_path)
    assert all(line.get("rss_mb") is None for line in lines)
    assert lines[-1]["caller_memory_mb"] is None


def test_a_container_the_stage_starts_is_followed_from_its_cidfile(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """DeepVariant: run_deepvariant.sh starts its own container and writes its
    id to a cidfile. The stage attaches once the id is there; the container is
    new, so its peak is not reset."""
    cidfile = tmp_path / "deepvariant.cid"
    cgroup = _cgroup(tmp_path / "libpod-feed.scope", anon_mib=64, peak_mib=300)
    attached: list[tuple[str, bool]] = []

    def attach(container: str, *, reset_peak: bool) -> ContainerMemory:
        attached.append((container, reset_peak))
        return ContainerMemory(cgroup, reset_peak=reset_peak)

    monkeypatch.setattr(population, "attach_container_memory", attach)

    result = _run_stage(
        tmp_path,
        f"import time; time.sleep(0.2); open({str(cidfile)!r}, 'w').write('feed\\n'); "
        "time.sleep(0.4)",
        container_cidfile=cidfile,
    )

    assert attached == [("feed", False)]
    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == 64.0
    assert metadata["memory_source"] == ANON_SOURCE
    assert metadata["memory_ceiling_mb"] == 300.0
    assert metadata["memory_ceiling_source"] == SAMPLED_CEILING_SOURCE
    assert metadata["memory_container"] == "feed"


def test_a_cidfile_that_never_names_a_container_is_not_measured(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def never(container: str, *, reset_peak: bool) -> ContainerMemory:
        raise AssertionError("attached to a container no cidfile named")

    monkeypatch.setattr(population, "attach_container_memory", never)
    cidfile = tmp_path / "deepvariant.cid"

    result = _run_stage(tmp_path, "pass", container_cidfile=cidfile)

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] is None
    assert metadata["memory_source"] == "not_measured"
    assert str(cidfile) in str(metadata["memory_not_measured_reason"])


def test_a_host_stage_still_records_its_process_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A stage with no container is the host's own processes, which the tree sees."""

    def never(container: str, *, reset_peak: bool) -> ContainerMemory:
        raise AssertionError("a host stage opened a container's cgroup")

    monkeypatch.setattr(population, "attach_container_memory", never)
    monkeypatch.setattr(population, "_read_process_tree_usage", lambda pid: (12.5, {pid: 1.0}))

    result = _run_stage(tmp_path, "pass")

    metadata = result.telemetry.to_metadata(project_root=tmp_path)
    assert metadata["max_rss_mb"] == 12.5
    assert metadata["memory_source"] == "process_tree"
    assert metadata["memory_ceiling_mb"] is None
    assert metadata["memory_ceiling_source"] is None


def test_a_run_summary_says_where_its_memory_came_from() -> None:
    base = dict(
        start_time_utc="2026-11-19T10:00:00Z",
        end_time_utc="2026-11-19T10:00:01Z",
        duration_seconds=1.0,
        sampling_interval_seconds=1.0,
        mean_cpu_percent=None,
        max_cpu_percent=None,
        max_process_count=0,
        resource_samples_count=0,
        resource_usage_path=Path("stage.jsonl"),
    )
    unmeasured = population.PopResourceTelemetry(
        **base, max_rss_mb=None, memory_source="not_measured",
        memory_ceiling_source="not_measured",
    )
    measured = population.PopResourceTelemetry(
        **base, max_rss_mb=50.0, memory_source=RU_MAXRSS_SOURCE,
        memory_ceiling_mb=400.0, memory_ceiling_source=CEILING_SOURCE,
    )

    summary = population.summarize_pop_resource_telemetry(
        [unmeasured, measured], project_root=Path("."), declared_threads=1,
        declared_memory_gb=1.0,
    )

    assert summary["max_rss_mb"] == 50.0
    assert summary["memory_ceiling_mb"] == 400.0
    assert summary["memory_sources"] == ["not_measured", RU_MAXRSS_SOURCE]
    assert summary["stage_count_memory_not_measured"] == 1


def test_a_summary_of_stages_with_no_memory_samples_has_no_parallel_peak(
    tmp_path: Path,
) -> None:
    """Container stages write no process-tree memory into their samples: their
    parallel peak is unmeasured, never 0."""
    usage = tmp_path / "stage.resource_usage.jsonl"
    usage.write_text(
        '{"timestamp_utc": "2026-11-19T10:00:00Z", "rss_mb": null, "anon_mb": 5.0}\n',
        encoding="utf-8",
    )
    record = population.PopResourceTelemetry(
        start_time_utc="2026-11-19T10:00:00Z",
        end_time_utc="2026-11-19T10:00:01Z",
        duration_seconds=1.0,
        sampling_interval_seconds=1.0,
        max_rss_mb=50.0,
        mean_cpu_percent=None,
        max_cpu_percent=None,
        max_process_count=0,
        resource_samples_count=1,
        resource_usage_path=usage,
        memory_source=RU_MAXRSS_SOURCE,
    )

    summary = population.summarize_pop_resource_telemetry(
        [record], project_root=tmp_path, declared_threads=1, declared_memory_gb=1.0
    )

    assert summary["observed_parallel_peak_rss_mb"] is None
    assert summary["observed_parallel_peak_memory_gb"] is None


# --- The kernel's own behaviour, in a real container --------------------------------

TEST_IMAGE = os.environ.get("SNP_PIPELINE_TEST_IMAGE", "")
needs_image = pytest.mark.skipif(
    not TEST_IMAGE or shutil.which("podman") is None,
    reason="SNP_PIPELINE_TEST_IMAGE names no built image, or podman is missing",
)
# Stand-in callers: one reserves N MiB, touches every page so it is
# resident, and exits at once -- a stage shorter than one sampling interval;
# another reads a file in 1 MiB pieces, keeping none of it; a third holds
# N MiB for a while.
ALLOCATE = (
    "import sys; n = int(sys.argv[1]) * 2**20; b = bytearray(n); "
    "b[::4096] = bytes(len(b[::4096]))"
)
READ = (
    "import sys\n"
    "with open(sys.argv[1], 'rb', buffering=0) as f:\n"
    "    while f.read(2**20): pass\n"
)
HOLD = ALLOCATE + "; import time; time.sleep(float(sys.argv[2]))"
# What a caller wrapper does when a stage asks for a report.
UNDER_THE_MEASURE = (
    'exec podman exec "$0" /usr/bin/time -a -f %M -o "$SNP_PIPELINE_MEMORY_REPORT" "$@"'
)


@pytest.fixture()
def container(tmp_path: Path) -> str:
    """The image alone -- no toolkit checkout mounted, so whatever measures
    must be in it -- with the test's directory as its workspace, as a
    scenario's container mounts its study."""
    name = f"snp-pipeline-memory-test-{uuid.uuid4().hex[:8]}"
    started = subprocess.run(
        [
            "podman", "run", "-d", "--rm", "--network=none", "--env", "UV_NO_SYNC=1",
            "-v", f"{tmp_path}:/workspace", "--name", name, TEST_IMAGE,
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert started.returncode == 0, started.stderr
    try:
        # Caches the interpreter's files before any measured stage.
        subprocess.run(["podman", "exec", name, "python3", "-c", "pass"], check=True)
        yield name
    finally:
        subprocess.run(["podman", "rm", "-f", name], capture_output=True, check=False)


def _measure(tmp_path: Path, name: str, label: str, *command: str) -> dict[str, object]:
    result = population.run_command_with_resource_telemetry(
        ["bash", "-c", UNDER_THE_MEASURE, name, *command],
        cwd=tmp_path,
        stdout_path=tmp_path / "logs" / f"{label}.stdout.log",
        stderr_path=tmp_path / "logs" / f"{label}.stderr.log",
        resource_usage_path=tmp_path / "logs" / f"{label}.resource_usage.jsonl",
        sampling_interval_seconds=1.0,
        container=name,
    )
    assert result.exit_code == 0, (tmp_path / "logs" / f"{label}.stderr.log").read_text()
    return result.telemetry.to_metadata(project_root=tmp_path)


@needs_image
def test_a_small_caller_that_is_not_python_is_small(tmp_path: Path, container: str) -> None:
    """No measuring program's memory under the caller's: a Python wrapper
    gave every program its own 11-15 MiB."""
    for label, command in (("true", ["true"]), ("sleep", ["sleep", "0.3"])):
        metadata = _measure(tmp_path, container, label, *command)
        assert metadata["memory_source"] == RU_MAXRSS_SOURCE, metadata
        caller = metadata["max_rss_mb"]
        assert isinstance(caller, float) and caller < 5, (label, caller)


@needs_image
def test_a_short_stand_in_caller_reports_the_memory_it_reserved(
    tmp_path: Path, container: str
) -> None:
    """300, 100 and 10 MiB, each reserved and released in well under a second,
    one after another in one container. The caller memory is the program's
    own peak; the Python interpreter that reserves it adds about 9 MiB. The
    ceiling holds what was reserved, and is each stage's own: the 100 after
    the 300 would read 300 without the reset. It may be a few MiB below the
    caller memory: a resident set counts pages of shared files (the
    interpreter's) another cgroup was charged for."""
    for mib in (300, 100, 10):
        metadata = _measure(tmp_path, container, f"alloc{mib}", "python3", "-c", ALLOCATE, str(mib))
        assert metadata["memory_source"] == RU_MAXRSS_SOURCE, metadata
        assert metadata["memory_ceiling_source"] == CEILING_SOURCE, metadata
        caller, ceiling = metadata["max_rss_mb"], metadata["memory_ceiling_mb"]
        assert isinstance(caller, float) and isinstance(ceiling, float)
        assert mib <= caller <= mib * 1.03 + 12, (mib, caller)
        assert mib <= ceiling <= mib * 1.05 + 20, (mib, caller, ceiling)


@needs_image
def test_a_file_a_caller_reads_counts_in_the_ceiling_not_in_its_memory(
    tmp_path: Path, container: str
) -> None:
    """200 MiB read through the file cache by a caller that keeps none of it,
    then a 10 MiB stage, whose ceiling must not inherit the 200.

    The file is written on the host and dropped from the host's cache, so the
    container is charged for it when it reads it: were it still cached, the
    reading would charge nothing and the ceiling could not show it."""
    data = tmp_path / "reads.bin"
    with data.open("wb") as handle:
        for _ in range(200):
            handle.write(os.urandom(MIB))
        handle.flush()
        os.fsync(handle.fileno())
        os.posix_fadvise(handle.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)

    read = _measure(tmp_path, container, "read", "python3", "-c", READ, "/workspace/reads.bin")
    after = _measure(tmp_path, container, "after", "python3", "-c", ALLOCATE, "10")

    assert isinstance(read["max_rss_mb"], float) and read["max_rss_mb"] < 30, read
    assert isinstance(read["memory_ceiling_mb"], float) and read["memory_ceiling_mb"] >= 200, read
    assert isinstance(after["memory_ceiling_mb"], float) and after["memory_ceiling_mb"] < 40, after


@needs_image
def test_a_stage_whose_peak_another_stage_reset_has_no_ceiling(
    tmp_path: Path, container: str
) -> None:
    """Two stages overlapping in one container, neither told of the other (two
    cohorts sharing it). The first holds 200 MiB long enough to be sampled,
    frees them, and waits; the second resets the peak then, which moves the
    first's down to the usage of that moment (Linux 6.18). The first must not
    report a ceiling below its own memory without saying why."""
    import threading
    import time

    results: dict[str, dict[str, object]] = {}
    peaks_then_frees = (
        "import time; b = bytearray(200 * 2**20); b[::4096] = bytes(len(b[::4096])); "
        "time.sleep(2.5); del b; time.sleep(2.5)"
    )

    def run(label: str, *command: str) -> None:
        results[label] = _measure(tmp_path, container, label, *command)

    first = threading.Thread(target=run, args=("peaks", "python3", "-c", peaks_then_frees))
    first.start()
    time.sleep(3.5)  # the first has freed its 200 MiB by now
    run("resets", "true")
    first.join(30)

    peaks = results["peaks"]
    caller, ceiling = peaks["max_rss_mb"], peaks["memory_ceiling_mb"]
    assert isinstance(caller, float) and caller >= 200, peaks
    assert ceiling is None, peaks
    assert "reset by a concurrent stage" in str(peaks["memory_ceiling_not_measured_reason"])
