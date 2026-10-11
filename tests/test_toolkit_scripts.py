"""Where a caller's wrapper is found, and how a run records it.

Every caller command runs a wrapper from this toolkit's scripts/. The commands
used to name it `./scripts/run_<caller>.sh`, relative to the working directory
-- a study's root -- so a study had to carry symlinks into the toolkit, and one
without them failed every caller run. The wrapper is now found beside the
snp_pipeline that is running, on whichever side runs the command.

What a run records still names it `./scripts/run_<caller>.sh`: its place in
the toolkit, the same on every machine and the string every record written
before carried. So a fingerprint does not change with the working directory,
with what a study keeps in its own scripts/, or with where the toolkit is
checked out; and a study that still carries the symlinks gets the fingerprint
it always got.

Nothing here needs data, podman or a study: it passes on an empty tree.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shlex
import subprocess
from collections.abc import Iterator
from pathlib import Path
from typing import Any
from unittest.mock import Mock, patch

import pytest
import yaml

from conftest import FakePodman
from snp_pipeline import population, toolkit_scripts
from snp_pipeline.caller_interface import SUPPORTED_CALLERS, build_caller_command
from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import load_population_config
from snp_pipeline.run_caller import build_execution_fingerprint, main, read_caller_version
from snp_pipeline.toolkit_scripts import (
    ToolkitScript,
    caller_wrapper,
    recorded_command,
    toolkit_root,
    toolkit_script,
)
from test_pop_run_provenance import (
    CALLERS,
    MODULES,
    _install_fake_callers,
    _run,
    _write_population_config,
)

TOOLKIT = Path(__file__).resolve().parents[1]
# The wrapper each population runner's stages execute.
POPULATION_WRAPPERS = {
    "freebayes": ("run_freebayes.sh",),
    "gatk": ("run_gatk.sh",),
    "deepvariant_glnexus": ("run_deepvariant.sh", "run_glnexus.sh"),
    "pop_var_caller": ("run_pop_var_caller.sh",),
}


@pytest.fixture(autouse=True)
def toolkit_found_afresh() -> Iterator[None]:
    """Each test resolves the toolkit itself, from wherever it has moved to.

    toolkit_root() caches its first answer for the process. Left warm, a test
    that changes directory would be checking the answer some earlier test got
    from the repository root, and a toolkit_root() that returned the working
    directory would pass unnoticed.
    """
    toolkit_root.cache_clear()
    yield
    toolkit_root.cache_clear()


def _empty_study(tmp_path: Path, name: str = "study") -> Path:
    """A study root with no scripts/ of its own, as a new study starts."""
    study = tmp_path / name
    study.mkdir()
    assert not (study / "scripts").exists()
    return study


def _decoy_scripts(study: Path) -> None:
    """A study scripts/ holding wrappers that are not the toolkit's."""
    scripts = study / "scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("run_freebayes.sh", "run_gatk.sh", "run_deepvariant.sh",
                 "run_pop_var_caller.sh", "run_glnexus.sh", "run_caller.sh"):
        decoy = scripts / name
        decoy.write_text("#!/usr/bin/env bash\necho decoy >&2\nexit 99\n", encoding="utf-8")
        decoy.chmod(0o755)


def _symlinked_scripts(study: Path) -> None:
    """The study's scripts/ as test_giab_1000 keeps it: symlinks into the toolkit."""
    scripts = study / "scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("run_freebayes.sh", "run_gatk.sh", "run_deepvariant.sh",
                 "run_pop_var_caller.sh", "run_glnexus.sh"):
        (scripts / name).symlink_to(TOOLKIT / "scripts" / name)


# --- The helper ----------------------------------------------------------------


def test_the_toolkit_is_the_checkout_that_is_running(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Not the working directory, which is a study's, whatever it holds."""
    monkeypatch.chdir(tmp_path)
    toolkit_root.cache_clear()

    assert toolkit_root() == TOOLKIT
    assert (toolkit_root() / "src" / "snp_pipeline" / "toolkit_scripts.py").is_file()


@pytest.mark.parametrize("caller", sorted({*SUPPORTED_CALLERS, "glnexus"}))
def test_each_caller_wrapper_is_the_toolkits_and_runs(caller: str) -> None:
    wrapper = caller_wrapper(caller)

    assert wrapper == toolkit_script(f"run_{caller}.sh")
    assert wrapper.name == f"scripts/run_{caller}.sh"
    assert wrapper.path == TOOLKIT / "scripts" / f"run_{caller}.sh"
    assert wrapper.path.is_file() and os.access(wrapper.path, os.X_OK)
    assert wrapper.recorded == f"./scripts/run_{caller}.sh"


def test_a_script_the_toolkit_lacks_is_refused_naming_where_it_looked() -> None:
    with pytest.raises(InputValidationError) as raised:
        toolkit_script("run_no_such_caller.sh")

    assert raised.value.code == "TOOLKIT_SCRIPT_MISSING"
    assert str(TOOLKIT / "scripts" / "run_no_such_caller.sh") in str(raised.value)


def test_a_script_that_is_not_executable_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Found but not runnable would fail at run time with 126; say it now."""
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts" / "run_freebayes.sh").write_text("#!/usr/bin/env bash\n")
    monkeypatch.setattr(toolkit_scripts, "toolkit_root", lambda: tmp_path)

    with pytest.raises(InputValidationError) as raised:
        toolkit_script("run_freebayes.sh")

    assert raised.value.code == "TOOLKIT_SCRIPT_MISSING"


@pytest.mark.parametrize("name", ["", "scripts/run_gatk.sh", "../run_gatk.sh", ".."])
def test_only_a_file_name_in_scripts_is_accepted(name: str) -> None:
    with pytest.raises(ValueError):
        toolkit_script(name)


def test_a_recorded_command_names_the_wrapper_by_its_place_in_the_toolkit() -> None:
    wrapper = caller_wrapper("freebayes")
    pipeline = f"'{wrapper.path}' '--targets' 'a.bed' | bgzip -c > 'raw.vcf.gz'"

    recorded = recorded_command(
        [str(wrapper.path), "--version", "bash", "-c", pipeline, "source/ref.fa"]
    )

    assert recorded == [
        "./scripts/run_freebayes.sh",
        "--version",
        "bash",
        "-c",
        "'./scripts/run_freebayes.sh' '--targets' 'a.bed' | bgzip -c > 'raw.vcf.gz'",
        "source/ref.fa",
    ]
    assert recorded_command(recorded) == recorded
    assert recorded_command(["bcftools", "norm"]) == ["bcftools", "norm"]


def test_a_recorded_command_rewrites_only_a_wrapper_path_standing_alone() -> None:
    """The toolkit's path inside another path, after an option's `=`, or naming
    a file that is not one of its scripts is data, and stays as it is."""
    wrapper = caller_wrapper("gatk")
    scripts = f"{TOOLKIT}/scripts"
    untouched = [
        f"/backup{wrapper.path}",
        f"--intervals={wrapper.path}",
        f"{scripts}/regions.bed",
        f"{wrapper.path}.bak",
        f"{scripts}/",
        f"cat '/backup{wrapper.path}' {scripts}/regions.bed --x={wrapper.path}",
        f"cat {wrapper.path}x '{wrapper.path}x'",
    ]

    assert recorded_command(untouched) == untouched


def test_a_wrapper_token_in_a_shell_string_is_rewritten_bare_or_quoted() -> None:
    wrapper = caller_wrapper("freebayes")

    recorded = recorded_command(
        [
            f"{wrapper.path} --version",
            f"set -o pipefail; '{wrapper.path}' '--targets' 'a.bed'\t| bgzip",
        ]
    )

    assert recorded == [
        "./scripts/run_freebayes.sh --version",
        "set -o pipefail; './scripts/run_freebayes.sh' '--targets' 'a.bed'\t| bgzip",
    ]


def test_a_toolkit_path_with_a_quote_is_still_recorded_by_its_place(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FreeBayes' pipeline quotes the wrapper the shell's way, so a quote in the
    toolkit's path is escaped inside it; that spelling is still the wrapper."""
    from snp_pipeline import pop_freebayes

    toolkit = tmp_path / "it's a toolkit"
    (toolkit / "scripts").mkdir(parents=True)
    script = toolkit / "scripts" / "run_freebayes.sh"
    script.write_text("#!/usr/bin/env bash\n", encoding="utf-8")
    script.chmod(0o755)
    monkeypatch.setattr(toolkit_scripts, "toolkit_root", lambda: toolkit)
    pipeline = (
        pop_freebayes._shell_join([str(script), "--targets", "a.bed"])
        + " | bgzip -c > 'raw.vcf.gz'"
    )
    assert "'\"'\"'" in pipeline

    recorded = recorded_command(["bash", "-c", pipeline, str(script)])

    assert recorded == [
        "bash",
        "-c",
        "'./scripts/run_freebayes.sh' '--targets' 'a.bed' | bgzip -c > 'raw.vcf.gz'",
        "./scripts/run_freebayes.sh",
    ]


def test_the_command_line_prints_where_this_side_keeps_each_script(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """What a command built on the host runs inside the container: it names a
    script, never a host path, and the side running it answers for itself."""
    assert toolkit_scripts.main(["run_freebayes.sh", "run_gatk.sh"]) == 0

    printed = capsys.readouterr().out.splitlines()
    assert printed == [
        str(TOOLKIT / "scripts" / "run_freebayes.sh"),
        str(TOOLKIT / "scripts" / "run_gatk.sh"),
    ]


def test_the_command_line_fails_naming_a_script_it_lacks(
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = toolkit_scripts.main(["run_freebayes.sh", "run_no_such_caller.sh"])

    assert status != 0
    error = capsys.readouterr().err
    assert "TOOLKIT_SCRIPT_MISSING" in error
    assert "run_no_such_caller.sh" in error


_RELATIVE_WRAPPER = re.compile(
    r"""["']\./scripts/run_(caller|freebayes|gatk|deepvariant|pop_var_caller|glnexus)\.sh"""
)


def test_no_toolkit_source_runs_a_wrapper_relative_to_the_working_directory() -> None:
    """The regression this module exists to prevent: a string naming
    `./scripts/run_<caller>.sh`, which resolves against a study's root. The
    wrappers' own search for run_caller.sh is held by
    test_caller_wrapper_launchers, which runs them."""
    sources = [
        *sorted((TOOLKIT / "src").rglob("*.py")),
        *sorted((TOOLKIT / "scripts").glob("*.py")),
    ]
    offenders = [
        f"{path.relative_to(TOOLKIT)}:{number}: {line.strip()}"
        for path in sources
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
        if _RELATIVE_WRAPPER.search(line) and not line.lstrip().startswith("#")
    ]

    assert offenders == []


# --- GIAB: run_caller builds, runs and records the command ----------------------


def _giab_manifest(caller: str) -> dict[str, Any]:
    return {
        "run": {"run_id": "run", "sample_id": "HG002", "caller": caller},
        "inputs": {
            "reference_build": "GRCh38",
            "reference_fasta": "source/ref.fa",
            "reference_fasta_fai": "source/ref.fa.fai",
            "reads_bam": "source/sample.bam",
            "reads_bam_bai": "source/sample.bam.bai",
            "intervals_bed": "source/regions.bed",
            "repeat_catalog": "data/ref.repeats.parquet",
        },
        "resources": {"threads": 2, "memory_gb": 4},
        "runtime": {
            "telemetry_sampling_interval_seconds": 60,
            "calculate_output_checksums": False,
            "existing_output_policy": "reuse",
        },
        "params": {"model_type": "WGS"},
        "caller_args": [],
    }


@pytest.mark.parametrize("caller", sorted(SUPPORTED_CALLERS))
def test_every_giab_command_runs_the_toolkits_wrapper_from_a_study_without_scripts(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(_empty_study(tmp_path))

    command = build_caller_command(_giab_manifest(caller), Path(f"results/{caller}"))

    wrapper = Path(command[0])
    assert wrapper == TOOLKIT / "scripts" / f"run_{caller}.sh"
    assert wrapper.is_file() and os.access(wrapper, os.X_OK)
    assert recorded_command(command) == [f"./scripts/run_{caller}.sh", *command[1:]]


@pytest.mark.parametrize("caller", sorted(SUPPORTED_CALLERS))
def test_a_giab_command_is_recorded_alike_from_any_directory(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The working directory, and a scripts/ of the study's own, change nothing."""
    manifest = _giab_manifest(caller)
    output_dir = Path(f"results/{caller}")
    monkeypatch.chdir(_empty_study(tmp_path))
    plain = build_caller_command(manifest, output_dir)

    decoyed = _empty_study(tmp_path, "decoyed")
    _decoy_scripts(decoyed)
    monkeypatch.chdir(decoyed)
    elsewhere = build_caller_command(manifest, output_dir)

    assert elsewhere == plain
    assert recorded_command(elsewhere)[0] == f"./scripts/run_{caller}.sh"


@pytest.mark.parametrize("caller", ["freebayes", "gatk"])
def test_the_version_probe_asks_the_toolkits_wrapper(caller: str, tmp_path: Path) -> None:
    study = _empty_study(tmp_path)
    _decoy_scripts(study)
    completed = subprocess.CompletedProcess(
        args=[], returncode=0, stdout=f"{caller} 1.0\n", stderr=""
    )
    with patch("snp_pipeline.run_caller.subprocess.run", return_value=completed) as run:
        assert read_caller_version(caller, cwd=study) == f"{caller} 1.0"

    assert run.call_args.args[0] == [str(TOOLKIT / "scripts" / f"run_{caller}.sh"), "--version"]
    assert run.call_args.kwargs["cwd"] == study


def test_run_caller_runs_the_toolkits_wrapper_and_records_it_as_before(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The process gets the toolkit's path; command.sh, run_metadata.json and the
    reuse fingerprint get `./scripts/run_freebayes.sh`, as every earlier run
    recorded it -- so no earlier run stops being reusable."""
    study = _empty_study(tmp_path)
    monkeypatch.chdir(study)
    # The run reserves a caller slot: a budget of the study's own, not this machine's.
    monkeypatch.delenv("SNP_PIPELINE_CONFIG", raising=False)
    (study / "config").mkdir(exist_ok=True)
    (study / "config" / "machine.local.yaml").write_text(
        "execution:\n  max_threads: 8\n  max_memory_gb: 16\n", encoding="utf-8"
    )
    manifest = _giab_manifest("freebayes")
    (study / "manifest.yaml").write_text(yaml.safe_dump(manifest), encoding="utf-8")
    caller_provenance = {
        "caller_version": "1.3.6",
        "container_image": "image",
        "container_image_id": "sha256:id",
        "container_image_digest": "sha256:digest",
    }
    started: list[list[str]] = []
    # Exits at once, writing nothing: the run then fails output validation,
    # after it has recorded what it ran.
    process = Mock(pid=123, returncode=0)
    process.poll.return_value = 0

    def popen(command, **_kwargs):
        started.append(list(command))
        return process

    with (
        patch("snp_pipeline.run_caller.validate_input_files", return_value=[]),
        patch("snp_pipeline.run_caller.collect_input_provenance", return_value={}),
        patch(
            "snp_pipeline.run_caller.collect_caller_provenance", return_value=caller_provenance
        ),
        patch("snp_pipeline.run_caller.subprocess.Popen", side_effect=popen),
        patch("snp_pipeline.run_caller._read_process_tree_usage", return_value=(0, {})),
    ):
        main(["--caller", "freebayes", "--manifest", "manifest.yaml", "--output-dir", "out"])

    (executed,) = started
    assert executed[0] == str(TOOLKIT / "scripts" / "run_freebayes.sh")
    previously = ["./scripts/run_freebayes.sh", *executed[1:]]
    output = study / "out"
    assert shlex.split(output.joinpath("command.sh").read_text().splitlines()[-1]) == previously
    metadata = json.loads(output.joinpath("run_metadata.json").read_text())
    assert metadata["executed_command"] == previously
    expected, _ = build_execution_fingerprint(
        manifest=yaml.safe_load(output.joinpath("effective_config.yaml").read_text()),
        input_provenance={},
        caller_provenance=caller_provenance,
        command=previously,
    )
    assert metadata["execution_fingerprint"] == expected
    for record in output.iterdir():
        assert str(TOOLKIT) not in record.read_text(errors="replace"), record.name


# --- Population: every runner's stages -----------------------------------------


def _wrapper_of(command: tuple[str, ...]) -> str:
    """The program a stage runs: FreeBayes' is the head of a shell pipeline."""
    if command[0] == "bash":
        return shlex.split(command[-1])[0]
    return command[0]


@pytest.mark.parametrize("caller", CALLERS)
def test_every_population_stage_runs_the_toolkits_wrapper_from_a_study_without_scripts(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    assert not (tmp_path / "scripts").exists()
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    executed = _install_fake_callers(monkeypatch, MODULES[caller])

    _run(caller, config, tmp_path / "results" / "callers" / caller)

    assert executed, "no stage ran; this test is watching nothing"
    programs = {_wrapper_of(stage["command"]) for stage in executed}
    # pop_var_caller restricts its cohort VCF to the regions with the host's
    # bcftools, as a managed run's wrapper does; every other stage is a wrapper.
    host_tools = {"bcftools"} if caller == "pop_var_caller" else set()
    assert programs & {"bcftools"} == host_tools
    wrappers = programs - host_tools
    expected = {str(TOOLKIT / "scripts" / name) for name in POPULATION_WRAPPERS[caller]}
    assert wrappers == expected
    assert all(Path(path).is_file() and os.access(path, os.X_OK) for path in wrappers)


@pytest.mark.parametrize("caller", CALLERS)
def test_no_population_record_names_where_the_toolkit_is_checked_out(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """command.sh, run_metadata.json, run_manifest.json and every fingerprint
    sidecar name the wrapper `./scripts/...`, as they always did."""
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    _install_fake_callers(monkeypatch, MODULES[caller])
    output_dir = tmp_path / "results" / "callers" / caller

    _run(caller, config, output_dir)

    records = [path for path in output_dir.rglob("*") if path.is_file()]
    naming = [path for path in records if str(TOOLKIT) in path.read_text(errors="replace")]
    assert naming == []
    sidecars = [path for path in records if path.name.endswith(".fingerprint.json")]
    recorded = "\n".join(path.read_text() for path in sidecars)
    for name in POPULATION_WRAPPERS[caller]:
        assert f"./scripts/{name}" in recorded
        assert f'"path": "scripts/{name}"' in recorded


def _captured_fingerprints(
    caller: str, monkeypatch: pytest.MonkeyPatch
) -> list[dict[str, Any]]:
    """The arguments of every fingerprint a runner's stages ask for."""
    calls: list[dict[str, Any]] = []
    real = population.build_pop_dependency_fingerprint

    def capture(**kwargs: Any):
        calls.append({**kwargs, "input_paths": tuple(kwargs["input_paths"])})
        return real(**calls[-1])

    monkeypatch.setattr(MODULES[caller], "build_pop_dependency_fingerprint", capture)
    return calls


def _stage_fingerprints(calls: list[dict[str, Any]]) -> list[str]:
    return [population.build_pop_dependency_fingerprint(**call).fingerprint for call in calls]


@pytest.mark.parametrize("caller", CALLERS)
def test_a_stage_fingerprint_ignores_the_working_directory_and_the_studys_scripts(
    caller: str,
    tmp_path: Path,
    tmp_path_factory: pytest.TempPathFactory,
    monkeypatch: pytest.MonkeyPatch,
    fake_podman: FakePodman,
) -> None:
    """Each stage's fingerprint, asked again from another directory and with a
    scripts/ in the study holding other wrappers, is the same fingerprint.

    The other directory is outside the study: a relative stage input -- a gVCF
    list, say -- is spelled against the working directory, which is not the
    wrapper's doing and not under test here.
    """
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    _install_fake_callers(monkeypatch, MODULES[caller])
    calls = _captured_fingerprints(caller, monkeypatch)
    _run(caller, config, tmp_path / "results" / "callers" / caller)
    assert any(
        isinstance(path, ToolkitScript) for call in calls for path in call["input_paths"]
    ), "no stage fingerprinted its wrapper; this test is watching nothing"
    without_scripts = _stage_fingerprints(calls)

    monkeypatch.chdir(tmp_path_factory.mktemp("elsewhere"))
    from_elsewhere = _stage_fingerprints(calls)
    _decoy_scripts(tmp_path)
    with_decoys = _stage_fingerprints(calls)
    monkeypatch.chdir(tmp_path)
    with_decoys_here = _stage_fingerprints(calls)

    assert from_elsewhere == without_scripts
    assert with_decoys == without_scripts
    assert with_decoys_here == without_scripts


@pytest.mark.parametrize("caller", CALLERS)
def test_a_stage_records_its_wrapper_by_toolkit_path_and_content(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The entry names the wrapper `scripts/run_<caller>.sh` and holds its
    SHA-256, and no size or mtime: those say where and when a file was
    checked out, not what it does."""
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    _install_fake_callers(monkeypatch, MODULES[caller])
    output_dir = tmp_path / "results" / "callers" / caller

    _run(caller, config, output_dir)

    sidecars = [json.loads(path.read_text()) for path in output_dir.rglob("*.fingerprint.json")]
    entries = [
        entry
        for sidecar in sidecars
        for entry in sidecar["payload"].get("inputs", [])
        if entry["path"].startswith("scripts/")
    ]
    assert entries, "no stage fingerprinted its wrapper; this test is watching nothing"
    # A new input kind is a new sidecar schema; the older ones stay readable.
    assert {sidecar["schema_version"] for sidecar in sidecars} == {
        "ibs-dependency-fingerprint-v3"
    }
    assert population.READABLE_DEPENDENCY_FINGERPRINT_SCHEMA_VERSIONS[1:] == (
        "ibs-dependency-fingerprint-v2",
        "ibs-dependency-fingerprint-v1",
    )
    expected = {
        f"scripts/{name}": {
            "kind": "toolkit_script",
            "path": f"scripts/{name}",
            "sha256": hashlib.sha256((TOOLKIT / "scripts" / name).read_bytes()).hexdigest(),
        }
        for name in POPULATION_WRAPPERS[caller]
    }
    assert {entry["path"] for entry in entries} == set(expected)
    assert all(entry == expected[entry["path"]] for entry in entries)


def _copied_toolkit(root: Path) -> Path:
    """The toolkit's scripts as another checkout of the same commit holds them."""
    (root / "scripts").mkdir(parents=True)
    for name in ("run_freebayes.sh", "run_gatk.sh", "run_deepvariant.sh",
                 "run_pop_var_caller.sh", "run_glnexus.sh", "run_caller.sh"):
        copy = root / "scripts" / name
        copy.write_bytes((TOOLKIT / "scripts" / name).read_bytes())
        copy.chmod(0o755)
    return root


def _edit_one_byte_keeping_size_and_mtime(path: Path) -> None:
    """The edit a size-and-mtime fingerprint cannot see."""
    before = path.stat()
    content = bytearray(path.read_bytes())
    index = content.index(b"Usage")
    content[index] = ord("u")
    path.write_bytes(bytes(content))
    os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
    assert path.stat().st_size == before.st_size


def test_a_wrapper_fingerprint_follows_content_not_size_or_mtime(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    toolkit = _copied_toolkit(tmp_path / "toolkit")
    monkeypatch.setattr(toolkit_scripts, "toolkit_root", lambda: toolkit)
    wrapper = toolkit / "scripts" / "run_gatk.sh"

    def fingerprint() -> str:
        return population.build_pop_dependency_fingerprint(
            command=[str(wrapper), "HaplotypeCaller"],
            input_paths=[caller_wrapper("gatk")],
            project_root=tmp_path,
        ).fingerprint

    original = fingerprint()
    os.utime(wrapper, ns=(1, 1))
    assert fingerprint() == original

    _edit_one_byte_keeping_size_and_mtime(wrapper)
    assert fingerprint() != original


@pytest.mark.parametrize(
    ("caller", "wrapper"),
    [
        ("freebayes", "run_freebayes.sh"),
        ("gatk", "run_gatk.sh"),
        ("pop_var_caller", "run_pop_var_caller.sh"),
    ],
)
def test_identical_wrappers_reuse_a_stage_and_an_edited_one_rebuilds_it(
    caller: str,
    wrapper: str,
    tmp_path: Path,
    tmp_path_factory: pytest.TempPathFactory,
    monkeypatch: pytest.MonkeyPatch,
    fake_podman: FakePodman,
) -> None:
    """Another checkout of the same wrapper -- touched, copied, on another
    machine -- reuses what this one built; a one-byte edit that keeps size and
    mtime rebuilds every stage that ran the wrapper."""
    first = _copied_toolkit(tmp_path_factory.mktemp("checkout") / "toolkit")
    monkeypatch.setattr(toolkit_scripts, "toolkit_root", lambda: first)
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    executed = _install_fake_callers(monkeypatch, MODULES[caller])
    _run(caller, config, output_dir)
    planned = len(executed)
    assert planned > 0

    executed.clear()
    os.utime(first / "scripts" / wrapper, ns=(10**18, 10**18))
    _run(caller, config, output_dir)
    assert executed == [], "a touched but identical wrapper rebuilt stages"

    second = _copied_toolkit(tmp_path_factory.mktemp("copy") / "elsewhere")
    monkeypatch.setattr(toolkit_scripts, "toolkit_root", lambda: second)
    _run(caller, config, output_dir)
    assert executed == [], "an identical copy of the toolkit rebuilt stages"

    _edit_one_byte_keeping_size_and_mtime(second / "scripts" / wrapper)
    _run(caller, config, output_dir)
    assert len(executed) == planned


@pytest.mark.parametrize("caller", CALLERS)
def test_a_stage_fingerprinted_by_its_wrappers_size_and_mtime_is_not_reused(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Before, a stage measured `scripts/run_<caller>.sh` by size and mtime,
    through the study's symlink into the toolkit. That fingerprint names
    neither the kind nor the content, so it never equals the new one: those
    stages are made again once, and nothing old passes for new."""
    _symlinked_scripts(tmp_path)
    monkeypatch.chdir(tmp_path)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    _install_fake_callers(monkeypatch, MODULES[caller])
    calls = _captured_fingerprints(caller, monkeypatch)
    _run(caller, config, tmp_path / "results" / "callers" / caller)
    with_wrapper = [
        call for call in calls if any(isinstance(p, ToolkitScript) for p in call["input_paths"])
    ]
    assert with_wrapper

    for call in with_wrapper:
        previously = {
            **call,
            "input_paths": tuple(
                Path(path.name) if isinstance(path, ToolkitScript) else path
                for path in call["input_paths"]
            ),
        }
        assert (
            population.build_pop_dependency_fingerprint(**call).fingerprint
            != population.build_pop_dependency_fingerprint(**previously).fingerprint
        )


def test_a_stage_without_a_wrapper_keeps_its_fingerprint(tmp_path: Path) -> None:
    """Data inputs are still measured by size and mtime: hashing every BAM
    would read the cohort to decide whether to read it."""
    data = tmp_path / "sample.bam"
    data.write_bytes(b"reads")

    fingerprint = population.build_pop_dependency_fingerprint(
        command=["bcftools", "norm"], input_paths=[data], project_root=tmp_path
    )

    (entry,) = fingerprint.payload["inputs"]
    assert set(entry) == {"path", "exists", "is_file", "is_dir", "size_bytes", "mtime_ns"}
    assert entry["path"] == "sample.bam"
