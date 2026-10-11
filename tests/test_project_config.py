from __future__ import annotations

import json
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


# --- What the development container mounts ---------------------------------
#
# The container helper used to carry one machine's disks as defaults. The
# mounts are configuration now: optional per machine, each one checked.


def _container_config(tmp_path: Path, body: str) -> Path:
    config = tmp_path / "machine.local.yaml"
    config.write_text("machine:\n  id: test-box\n" + body, encoding="utf-8")
    return config


def test_a_machine_without_a_container_section_mounts_nothing_extra(tmp_path: Path) -> None:
    config = load_machine_config(_write(tmp_path))

    assert config.container_mounts(base=tmp_path) == []


def test_container_mounts_follow_the_declared_roots(tmp_path: Path) -> None:
    root = tmp_path / "giab"
    root.mkdir()
    pop_var_caller_repo = tmp_path / "join"
    pop_var_caller_repo.mkdir()
    config = load_machine_config(
        _container_config(
            tmp_path,
            f"""
container:
  pop_var_caller_repo: {pop_var_caller_repo}
  data_mounts:
    giab:
      root: {root}
      writable:
        - coverage_regions
        - {root}/absolute_output
""",
        )
    )

    mounts = config.container_mounts(base=tmp_path)

    assert [(m.key, m.host, m.destination, m.mode) for m in mounts] == [
        ("container.data_mounts.giab.root", root, str(root), "ro"),
        (
            "container.data_mounts.giab.writable[0]",
            root / "coverage_regions",
            str(root / "coverage_regions"),
            "rw",
        ),
        (
            "container.data_mounts.giab.writable[1]",
            root / "absolute_output",
            str(root / "absolute_output"),
            "rw",
        ),
        ("container.pop_var_caller_repo", pop_var_caller_repo, "/opt/pop_var_caller", "rw"),
    ]


def test_container_roots_resolve_against_the_base_and_expand_placeholders(
    tmp_path: Path,
) -> None:
    workspace = tmp_path / "study"
    (workspace / "data" / "cohort").mkdir(parents=True)
    (tmp_path / "join").mkdir()
    config = load_machine_config(
        _container_config(
            tmp_path,
            """
roots:
  data: data
container:
  pop_var_caller_repo: ../join
  data_mounts:
    cohort:
      root: ${data}/cohort
""",
        )
    )

    mounts = config.container_mounts(base=workspace)

    assert [m.host for m in mounts] == [workspace / "data" / "cohort", tmp_path / "join"]
    assert mounts[0].destination == str(workspace / "data" / "cohort")


def test_a_configured_container_root_that_is_absent_is_named(tmp_path: Path) -> None:
    config = load_machine_config(
        _container_config(
            tmp_path,
            f"""
container:
  pop_var_caller_repo: {tmp_path / "no_pop_var_caller"}
  data_mounts:
    cohort:
      root: {tmp_path / "no_disk"}
""",
        )
    )

    with pytest.raises(InputValidationError) as raised:
        config.container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_MOUNT_MISSING"
    assert "container.data_mounts.cohort.root" in str(raised.value)
    assert "container.pop_var_caller_repo" in str(raised.value)
    assert str(tmp_path / "no_disk") in str(raised.value)


@pytest.mark.parametrize("writable", ["../escaped", "/elsewhere/output", "."])
def test_a_writable_output_must_lie_inside_its_root(tmp_path: Path, writable: str) -> None:
    root = tmp_path / "giab"
    root.mkdir()
    config = load_machine_config(
        _container_config(
            tmp_path,
            f"""
container:
  data_mounts:
    giab:
      root: {root}
      writable:
        - {writable}
""",
        )
    )

    with pytest.raises(InputValidationError) as raised:
        config.container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.giab.writable[0]" in str(raised.value)


@pytest.mark.parametrize(
    "body",
    [
        "container:\n  pop_var_caller_rep: /x\n",
        "container:\n  data_mounts:\n    giab:\n      roots: /x\n",
        "container:\n  data_mounts:\n    giab:\n      root: /x\n      writable: out\n",
        "container: [1]\n",
    ],
)
def test_a_misspelt_container_section_is_refused_not_ignored(tmp_path: Path, body: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_machine_config(_container_config(tmp_path, body))

    assert raised.value.code == "MACHINE_CONFIG_INVALID"


def test_container_mounts_cli_prints_tab_separated_lines(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    root = tmp_path / "giab"
    root.mkdir()
    config = _container_config(
        tmp_path,
        f"container:\n  data_mounts:\n    giab:\n      root: {root}\n"
        "      writable: [coverage_regions]\n",
    )
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--container-mounts"]) == 0

    assert capsys.readouterr().out.splitlines() == [
        f"{root}\t{root}\tro",
        f"{root}/coverage_regions\t{root}/coverage_regions\trw",
    ]


def test_container_mounts_cli_reports_errors_without_a_traceback(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    config = _container_config(
        tmp_path, f"container:\n  pop_var_caller_repo: {tmp_path / 'absent'}\n"
    )
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--container-mounts"]) == 2

    captured = capsys.readouterr()
    assert captured.out == ""
    assert "MACHINE_CONFIG_MOUNT_MISSING" in captured.err
    assert "container.pop_var_caller_repo" in captured.err


def test_the_example_declares_a_parseable_container_section() -> None:
    example = Path(__file__).resolve().parents[1] / "config" / "machine.example.yaml"

    config = load_machine_config(example)

    assert config.pop_var_caller_repo == Path("../pop_var_caller")
    assert sorted(config.data_mounts) == ["cohort", "giab"]
    assert config.data_mounts["giab"].writable == (Path("coverage_regions"),)


# --- Review round: what a mount may not do ----------------------------------


def _giab(tmp_path: Path, writable: str) -> Path:
    root = tmp_path / "giab"
    root.mkdir(exist_ok=True)
    return _container_config(
        tmp_path,
        f"container:\n  data_mounts:\n    giab:\n      root: {root}\n"
        f"      writable:\n        - {writable}\n",
    )


def test_a_writable_output_may_not_leave_its_root_through_a_symlink(tmp_path: Path) -> None:
    """The textual check passes `link/out`; the bind would land outside."""
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    config_path = _giab(tmp_path, "link/out")
    (tmp_path / "giab" / "link").symlink_to(elsewhere)

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config_path).container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.giab.writable[0]" in str(raised.value)
    assert str(elsewhere) in str(raised.value)
    assert not (elsewhere / "out").exists()


def test_a_placeholder_in_a_writable_entry_is_refused(tmp_path: Path) -> None:
    """Writable entries are relative to their root; a ${data} in one would
    resolve the root twice (<ws>/data/cohort/data/cohort/out)."""
    (tmp_path / "data" / "cohort").mkdir(parents=True)
    config_path = _container_config(
        tmp_path,
        "roots:\n  data: data\ncontainer:\n  data_mounts:\n    cohort:\n"
        "      root: ${data}/cohort\n      writable:\n        - ${data}/cohort/out\n",
    )

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.cohort.writable[0]" in str(raised.value)


@pytest.mark.parametrize("entry", ["null", "{a: b}", "7", "''", "[x]"])
def test_a_writable_entry_must_be_a_non_empty_string(tmp_path: Path, entry: str) -> None:
    config_path = _giab(tmp_path, entry)

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.giab.writable[0]" in str(raised.value)


@pytest.mark.parametrize(
    "body",
    [
        "container:\n  pop_var_caller_repo: 7\n",
        "container:\n  pop_var_caller_repo: {a: b}\n",
        "container:\n  data_mounts:\n    giab:\n      root: [x]\n",
    ],
)
def test_a_container_path_must_be_a_string(tmp_path: Path, body: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_machine_config(_container_config(tmp_path, body))

    assert raised.value.code == "MACHINE_CONFIG_INVALID"


def test_check_validates_the_container_section_too(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """--check must not pass on a configuration that `up` refuses."""
    from snp_pipeline.project_config import main

    config = _container_config(
        tmp_path, f"container:\n  pop_var_caller_repo: {tmp_path / 'absent'}\n"
    )
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 2

    assert "ERROR [MACHINE_CONFIG_MOUNT_MISSING]" in capsys.readouterr().err


def test_check_without_a_configuration_says_what_to_do_without_a_traceback(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """A fresh study runs --check before it has a configuration: the answer is
    the error's code and what to do, not a Python traceback around it."""
    from snp_pipeline.project_config import main

    monkeypatch.delenv(CONFIG_ENV_VAR, raising=False)
    monkeypatch.chdir(tmp_path)

    assert main(["--check"]) == 2

    captured = capsys.readouterr()
    assert captured.err.startswith("ERROR [MACHINE_CONFIG_MISSING] ")
    assert "machine.example.yaml" in captured.err
    assert "Traceback" not in captured.err


def test_check_cli_exits_non_zero_without_a_traceback(tmp_path: Path) -> None:
    """The same, as `python -m snp_pipeline.project_config --check` runs it."""
    import subprocess
    import sys

    env = {
        key: value
        for key, value in os.environ.items()
        if key not in {CONFIG_ENV_VAR, "PYTHONPATH"}
    }
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1] / "src")
    completed = subprocess.run(
        [sys.executable, "-m", "snp_pipeline.project_config", "--check"],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 2
    assert completed.stderr.startswith("ERROR [MACHINE_CONFIG_MISSING] ")
    assert "Traceback" not in completed.stderr


def test_check_without_an_interval_manifest_names_the_file_to_create(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    config = _write(tmp_path)
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 2

    captured = capsys.readouterr()
    assert captured.err.startswith("ERROR [INTERVAL_MANIFEST_MISSING] ")
    assert "config/intervals.manifest.yaml" in captured.err
    assert "intervals: {}" in captured.err


def test_check_passes_with_an_empty_interval_manifest(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    config = _write(tmp_path)
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n")
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 0

    assert "OK:" in capsys.readouterr().out


@pytest.mark.parametrize("character", ["\t", "\n", ":"])
def test_a_mount_path_the_helper_cannot_pass_on_is_refused(
    tmp_path: Path, character: str
) -> None:
    """Tabs and newlines would split the helper's lines; a colon would split
    podman's --volume host:container:mode."""
    pop_var_caller_repo = tmp_path / f"join{character}repo"
    pop_var_caller_repo.mkdir()
    config = tmp_path / "machine.local.yaml"
    config.write_text(
        "machine:\n  id: test-box\ncontainer:\n  pop_var_caller_repo: "
        + json.dumps(str(pop_var_caller_repo))
        + "\n",
        encoding="utf-8",
    )

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config).container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.pop_var_caller_repo" in str(raised.value)


@pytest.mark.parametrize(
    "roots",
    [
        # Two roots at the same container path.
        ("{tmp}/disk", "{tmp}/disk"),
        # One root inside another: the inner mount shadows part of the outer.
        ("{tmp}/disk", "{tmp}/disk/inner"),
    ],
)
def test_overlapping_container_destinations_are_refused(tmp_path: Path, roots) -> None:
    first, second = (Path(root.format(tmp=tmp_path)) for root in roots)
    second.mkdir(parents=True, exist_ok=True)
    first.mkdir(parents=True, exist_ok=True)
    config = _container_config(
        tmp_path,
        f"container:\n  data_mounts:\n    a:\n      root: {first}\n"
        f"    b:\n      root: {second}\n",
    )

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config).container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.a.root" in str(raised.value)
    assert "container.data_mounts.b.root" in str(raised.value)


@pytest.mark.parametrize(
    "destination",
    ["/opt", "/", "/workspace", "/workspace/data", "/snp_caller_benchmark", "/opt/pop_var_caller"],
)
def test_a_data_root_may_not_shadow_what_the_container_needs(
    tmp_path: Path, destination: str
) -> None:
    """A data root is mounted at its own path; at /opt it would hide the
    image's /opt/snp-pipeline-venv, at /workspace the study."""
    pop_var_caller_repo = tmp_path / "join"
    pop_var_caller_repo.mkdir()
    config = load_machine_config(
        _container_config(
            tmp_path,
            f"container:\n  pop_var_caller_repo: {pop_var_caller_repo}\n"
            f"  data_mounts:\n    disk:\n      root: {destination}\n",
        )
    )

    with pytest.raises(InputValidationError) as raised:
        config.container_mounts(base=tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "container.data_mounts.disk.root" in str(raised.value)


def test_the_toolkit_mount_the_helper_names_is_reserved(tmp_path: Path) -> None:
    root = tmp_path / "toolkit_checkout"
    root.mkdir()
    config = load_machine_config(
        _container_config(tmp_path, f"container:\n  data_mounts:\n    disk:\n      root: {root}\n")
    )

    assert config.container_mounts(base=tmp_path)
    with pytest.raises(InputValidationError):
        config.container_mounts(base=tmp_path, reserved=[str(root)])


def test_container_mounts_cli_takes_reserved_destinations(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    root = tmp_path / "toolkit_checkout"
    root.mkdir()
    config = _container_config(tmp_path, f"container:\n  data_mounts:\n    disk:\n      root: {root}\n")
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--container-mounts", "--reserve", str(root)]) == 2
    assert "container.data_mounts.disk.root" in capsys.readouterr().err


def test_container_mounts_cli_lists_the_data_roots_read_only_for_a_reader(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """A read-only page needs the data, not the outputs carved out of it nor
    the pop_var_caller checkout: every data root once, read-only."""
    from snp_pipeline.project_config import main

    first = tmp_path / "disk_one"
    second = tmp_path / "disk_two"
    checkout = tmp_path / "checkout"
    for directory in (first, second, checkout):
        directory.mkdir()
    config = _container_config(
        tmp_path,
        f"container:\n  pop_var_caller_repo: {checkout}\n  data_mounts:\n"
        f"    one:\n      root: {first}\n      writable: [outputs]\n"
        f"    two:\n      root: {second}\n",
    )
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--container-mounts", "--data-only"]) == 0

    assert capsys.readouterr().out.splitlines() == [
        f"{first}\t{first}\tro",
        f"{second}\t{second}\tro",
    ]


def test_data_only_is_an_option_of_the_mount_listing(tmp_path: Path, capsys) -> None:
    from snp_pipeline.project_config import main

    config = _container_config(tmp_path, "")

    with pytest.raises(SystemExit):
        main(["--config", str(config), "--data-only"])
    assert "--container-mounts" in capsys.readouterr().err


def test_data_only_neither_lists_nor_requires_the_caller_checkout(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """The data roots are all a reader needs, so a checkout this machine does
    not have is no reason to refuse them; the full listing still refuses it."""
    from snp_pipeline.project_config import main

    disk = tmp_path / "disk"
    disk.mkdir()
    config_path = _container_config(
        tmp_path,
        f"container:\n  pop_var_caller_repo: {tmp_path / 'absent_checkout'}\n"
        f"  data_mounts:\n    disk:\n      root: {disk}\n      writable: [outputs]\n",
    )
    config = load_machine_config(config_path)

    assert [
        (mount.key, mount.host, mount.mode)
        for mount in config.container_mounts(base=tmp_path, data_only=True)
    ] == [("container.data_mounts.disk.root", disk, "ro")]
    with pytest.raises(InputValidationError) as raised:
        config.container_mounts(base=tmp_path)
    assert raised.value.code == "MACHINE_CONFIG_MOUNT_MISSING"

    monkeypatch.chdir(tmp_path)
    assert main(["--config", str(config_path), "--container-mounts", "--data-only"]) == 0
    assert capsys.readouterr().out.splitlines() == [f"{disk}\t{disk}\tro"]
    assert main(["--config", str(config_path), "--container-mounts"]) == 2
    assert "container.pop_var_caller_repo" in capsys.readouterr().err


# -- what a read-only page mounts -----------------------------------------------


def _page_layout(tmp_path: Path) -> tuple[Path, Path, Path]:
    """A workspace whose results/ links into a "disk" beside it, which also
    holds a directory the page has no business reading, and a toolkit."""
    tmp_path = tmp_path.resolve()
    workspace = tmp_path / "study"
    toolkit = tmp_path / "toolkit"
    disk = tmp_path / "disk"
    for directory in (workspace, toolkit, disk / "runs" / "second", disk / "other_project"):
        directory.mkdir(parents=True)
    (workspace / "results").symlink_to(disk / "runs")
    return workspace, toolkit, disk


def test_a_page_mounts_the_real_path_of_what_it_reads_and_nothing_around_it(
    tmp_path: Path,
) -> None:
    from snp_pipeline.project_config import page_mounts

    workspace, toolkit, disk = _page_layout(tmp_path)

    found = page_mounts(
        [("roots.results", Path("results/second"))],
        base=workspace,
        visible=[workspace, toolkit],
    )

    assert [(m.key, m.host, m.destination, m.mode) for m in found.mounts] == [
        ("roots.results", disk / "runs" / "second", str(disk / "runs" / "second"), "ro")
    ]
    assert found.absent == []


def test_a_page_mounts_nothing_the_workspace_or_another_mount_already_shows(
    tmp_path: Path,
) -> None:
    from snp_pipeline.project_config import page_mounts

    workspace, toolkit, disk = _page_layout(tmp_path)
    (workspace / "tables").mkdir()

    found = page_mounts(
        [
            ("roots.results", Path("results/second")),
            ("--also", disk / "runs"),
            ("--also", Path("tables")),
            ("--also", toolkit),
            ("--also", disk / "runs"),
        ],
        base=workspace,
        visible=[workspace, toolkit],
    )

    assert [(m.key, str(m.host)) for m in found.mounts] == [("--also", str(disk / "runs"))]


def test_a_page_root_this_machine_does_not_have_is_reported_not_mounted(
    tmp_path: Path,
) -> None:
    from snp_pipeline.project_config import page_mounts

    workspace, toolkit, _disk = _page_layout(tmp_path)

    found = page_mounts(
        [("roots.results", Path("results/never_written"))],
        base=workspace,
        visible=[workspace, toolkit],
    )

    assert found.mounts == []
    assert found.absent == [("roots.results", workspace / "results" / "never_written")]


def test_a_page_mount_over_a_reserved_path_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.project_config import page_mounts

    workspace, toolkit, disk = _page_layout(tmp_path)
    second = disk / "runs" / "second"

    for reserved in (str(disk), str(second), str(second / "x")):
        with pytest.raises(InputValidationError) as raised:
            page_mounts(
                [("roots.results", Path("results/second"))],
                base=workspace,
                visible=[workspace, toolkit],
                reserved=[reserved],
            )
        assert raised.value.code == "PAGE_MOUNT_REFUSED"
        assert reserved in str(raised.value)


def test_a_page_mount_podman_cannot_be_handed_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.project_config import page_mounts

    workspace, toolkit, _disk = _page_layout(tmp_path)
    colon = tmp_path / "a:b"
    colon.mkdir()

    with pytest.raises(InputValidationError) as raised:
        page_mounts([("--also", colon)], base=workspace, visible=[workspace, toolkit])
    assert raised.value.code == "PAGE_MOUNT_REFUSED"
    assert "a colon" in str(raised.value)


def test_page_mounts_cli_lists_the_configured_roots_and_the_extra_ones(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    workspace, toolkit, disk = _page_layout(tmp_path)
    (disk / "baseline").mkdir()
    config = workspace / "machine.yaml"
    config.write_text(
        "machine:\n  id: page\nroots:\n  source: source\n  results: results/second\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(workspace)
    common = ["--config", str(config), "--visible", str(workspace), "--visible", str(toolkit)]

    # The results root by default, and a further directory with --also.
    assert main([*common, "--page-mounts", "--also", str(disk / "baseline")]) == 0
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [
        f"{disk / 'baseline'}\t{disk / 'baseline'}\tro",
        f"{disk / 'runs' / 'second'}\t{disk / 'runs' / 'second'}\tro",
    ]
    assert captured.err == ""

    # The roots asked for instead; one that is absent is a line of its own,
    # and a note, not a failure.
    assert main([*common, "--page-mounts", "--page-root", "source"]) == 0
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"{workspace / 'source'}\t-\tabsent"]
    assert "roots.source" in captured.err

    assert main([*common, "--page-mounts", "--reserve", str(disk)]) == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "PAGE_MOUNT_REFUSED" in captured.err


def test_page_mount_options_belong_to_the_page_listing(tmp_path: Path, capsys) -> None:
    from snp_pipeline.project_config import main

    config = _container_config(tmp_path, "")

    for options in (["--also", "x"], ["--visible", "x"], ["--page-root", "results"]):
        with pytest.raises(SystemExit):
            main(["--config", str(config), *options])
        assert "--page-mounts" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main(["--config", str(config), "--page-mounts", "--container-mounts"])
    capsys.readouterr()


# -- the vcfeval SDF a reference may declare ------------------------------------


def test_a_reference_may_declare_where_its_vcfeval_sdf_is(tmp_path: Path) -> None:
    """hap.py's vcfeval engine reads the reference as an RTG SDF, which the
    coverage benchmark builds once per reference; where it goes is this
    machine's to say, like the repeat catalog's."""
    path = _write(tmp_path)
    path.write_text(
        path.read_text().replace(
            "    repeat_catalog: ${data}/ref.repeats.parquet\n",
            "    repeat_catalog: ${data}/ref.repeats.parquet\n"
            "    vcfeval_sdf: ${data}/ref.sdf\n",
        )
    )

    config = load_machine_config(path)

    assert config.reference("grch38").vcfeval_sdf == tmp_path / "ref.sdf"
    # The runner builds it, so a machine that has not built it yet is not
    # missing an input.
    config.require_existing()


def test_a_reference_without_a_vcfeval_sdf_declares_none(tmp_path: Path) -> None:
    assert load_machine_config(_write(tmp_path)).reference("grch38").vcfeval_sdf is None


# -- region files a stage is about to read, checked against the manifest ----------

_BED = "chr1\t0\t100\nchr1\t200\t250\nchr2\t10\t20\n"


def _sha256(text: str) -> str:
    import hashlib

    return hashlib.sha256(text.encode()).hexdigest()


def _pin(manifest: Path, name: str, *, sha256: str, intervals=3, bases=160, contigs=2) -> Path:
    manifest.write_text(
        f"intervals:\n  {name}:\n    sha256: {sha256}\n    intervals: {intervals}\n"
        f"    bases: {bases}\n    contigs: {contigs}\n"
    )
    return manifest


def test_a_region_file_a_machine_interval_names_is_checked_against_its_pin(
    tmp_path: Path,
) -> None:
    """The manifest pins names; the machine configuration says which file a name
    is. A file a stage reads is pinned when an interval of the machine names it."""
    from snp_pipeline.project_config import verify_region_files

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)
    manifest = _pin(tmp_path / "intervals.manifest.yaml", "shared", sha256=_sha256(_BED))
    # Reached through another spelling of the same file.
    link = tmp_path / "link.bed"
    link.symlink_to(bed)

    pinned = verify_region_files(
        [link, tmp_path / "unpinned.bed"], intervals={"shared": bed}, manifest_path=manifest
    )

    assert pinned == {link: "shared", tmp_path / "unpinned.bed": None}


def test_a_pinned_region_file_whose_checksum_changed_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.project_config import verify_region_files

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED + "chr3\t0\t5\n")
    manifest = _pin(tmp_path / "intervals.manifest.yaml", "shared", sha256=_sha256(_BED))

    with pytest.raises(InputValidationError) as raised:
        verify_region_files([bed], intervals={"shared": bed}, manifest_path=manifest)

    assert raised.value.code == "INTERVAL_CHECKSUM_MISMATCH"
    assert "shared" in str(raised.value) and str(bed) in str(raised.value)


def test_a_pin_whose_extent_disagrees_with_its_file_is_refused(tmp_path: Path) -> None:
    """The checksum matches but the manifest's extent does not: the pin itself
    is wrong, and a run cannot say which regions it measured."""
    from snp_pipeline.project_config import verify_region_files

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)
    manifest = _pin(
        tmp_path / "intervals.manifest.yaml", "shared", sha256=_sha256(_BED), bases=999
    )

    with pytest.raises(InputValidationError) as raised:
        verify_region_files([bed], intervals={"shared": bed}, manifest_path=manifest)

    assert raised.value.code == "INTERVAL_EXTENT_MISMATCH"
    assert "bases" in str(raised.value)


def test_without_a_manifest_nothing_is_pinned(tmp_path: Path) -> None:
    from snp_pipeline.project_config import verify_region_files

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)

    assert verify_region_files(
        [bed], intervals={"shared": bed}, manifest_path=tmp_path / "absent.yaml"
    ) == {bed: None}


def test_the_machine_check_compares_the_extent_too(tmp_path: Path) -> None:
    from snp_pipeline.project_config import verify_intervals

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)
    manifest = _pin(
        tmp_path / "intervals.manifest.yaml", "shared", sha256=_sha256(_BED), intervals=4
    )

    with pytest.raises(InputValidationError) as raised:
        verify_intervals({"shared": bed}, manifest_path=manifest)

    assert raised.value.code == "INTERVAL_EXTENT_MISMATCH"


def test_a_region_pin_is_the_checksum_and_extent_a_manifest_records(tmp_path: Path) -> None:
    """One computation for what a manifest pins, shared by whoever writes or
    checks an entry."""
    from snp_pipeline.project_config import region_pin, region_sha256

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)

    assert region_sha256(bed) == _sha256(_BED)
    assert region_pin(bed) == {"sha256": _sha256(_BED), "intervals": 3, "contigs": 2, "bases": 160}
    assert list(region_pin(bed)) == ["sha256", "intervals", "contigs", "bases"]


def test_a_pin_written_from_region_pin_passes_the_check(tmp_path: Path) -> None:
    from snp_pipeline.project_config import region_pin, verify_intervals

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)
    pin = region_pin(bed)
    manifest = _pin(
        tmp_path / "intervals.manifest.yaml",
        "shared",
        sha256=pin["sha256"],
        intervals=pin["intervals"],
        bases=pin["bases"],
        contigs=pin["contigs"],
    )

    verify_intervals({"shared": bed}, manifest_path=manifest)


def test_a_changed_file_that_is_not_a_bed_is_still_reported_as_a_checksum_mismatch(
    tmp_path: Path,
) -> None:
    """The checksum is compared first, so a file that is no longer a BED at all
    is named as changed rather than failing to parse."""
    from snp_pipeline.project_config import verify_intervals

    bed = tmp_path / "regions.bed"
    bed.write_text("not a bed\n")
    manifest = _pin(tmp_path / "intervals.manifest.yaml", "shared", sha256=_sha256(_BED))

    with pytest.raises(InputValidationError) as raised:
        verify_intervals({"shared": bed}, manifest_path=manifest)

    assert raised.value.code == "INTERVAL_CHECKSUM_MISMATCH"


def test_same_file_sees_through_another_spelling(tmp_path: Path, monkeypatch) -> None:
    from snp_pipeline.project_config import same_file

    bed = tmp_path / "regions.bed"
    bed.write_text(_BED)
    (tmp_path / "link.bed").symlink_to(bed)
    monkeypatch.chdir(tmp_path)

    assert same_file(Path("link.bed"), bed)
    assert not same_file(bed, tmp_path / "other.bed")
    # Two spellings of one absent file are the same path.
    assert same_file(Path("absent.bed"), tmp_path / "absent.bed")


# --- The execution totals: the budget managed caller runs reserve slots from ------


def test_a_machine_declares_its_execution_totals(tmp_path: Path) -> None:
    config = load_machine_config(
        _container_config(tmp_path, "execution:\n  max_threads: 30\n  max_memory_gb: 110.5\n")
    )

    assert (config.execution.max_threads, config.execution.max_memory_gb) == (30, 110.5)


@pytest.mark.parametrize("body", ["", "execution: {}\n", "execution:\n"])
def test_a_machine_without_execution_totals_declares_none(tmp_path: Path, body: str) -> None:
    """Left out, each total is the machine's detected ceiling (caller_slots)."""
    config = load_machine_config(_container_config(tmp_path, body))

    assert (config.execution.max_threads, config.execution.max_memory_gb) == (None, None)


@pytest.mark.parametrize(
    ("body", "key"),
    [
        ("execution: [1]\n", "`execution`"),
        ("execution:\n  max_thread: 4\n", "max_thread"),
        ("execution:\n  max_threads: 0\n", "execution.max_threads"),
        ("execution:\n  max_threads: 2.5\n", "execution.max_threads"),
        ("execution:\n  max_threads: true\n", "execution.max_threads"),
        ("execution:\n  max_threads: '8'\n", "execution.max_threads"),
        ("execution:\n  max_memory_gb: 0\n", "execution.max_memory_gb"),
        ("execution:\n  max_memory_gb: -4\n", "execution.max_memory_gb"),
        ("execution:\n  max_memory_gb: false\n", "execution.max_memory_gb"),
        ("execution:\n  max_memory_gb: .inf\n", "execution.max_memory_gb"),
    ],
)
def test_an_invalid_execution_section_is_refused_naming_its_key(
    tmp_path: Path, body: str, key: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_machine_config(_container_config(tmp_path, body))

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert key in str(raised.value)


def test_the_report_prints_the_execution_totals_and_where_each_came_from(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline import resources
    from snp_pipeline.project_config import main

    monkeypatch.setattr(resources, "detected_execution_ceilings", lambda: (12, 40.0))
    config = _container_config(tmp_path, "execution:\n  max_threads: 30\n")

    assert main(["--config", str(config)]) == 0

    out = capsys.readouterr().out
    assert "execution: max_threads=30 (machine_config), max_memory_gb=40 (detected)" in out


def test_the_example_documents_the_execution_section() -> None:
    """Commented out, so a copied example runs on the detected ceilings."""
    example = Path(__file__).resolve().parents[1] / "config" / "machine.example.yaml"
    text = example.read_text(encoding="utf-8")

    assert "# execution:" in text
    assert "#   max_threads:" in text and "#   max_memory_gb:" in text
    config = load_machine_config(example)
    assert (config.execution.max_threads, config.execution.max_memory_gb) == (None, None)


# -- a named region source: a per-sample field or one interval -----------------------------


def test_a_region_source_resolves_a_sample_field_or_one_interval(machine) -> None:
    from snp_pipeline.project_config import RegionSource

    by_field = RegionSource(sample_field="noinconsistent_bed")
    by_interval = RegionSource(interval="fixture_regions")

    assert by_field.bed(machine, dataset="giab_trio", sample_id="HG003") == (
        machine.dataset("giab_trio").sample("HG003")["noinconsistent_bed"]
    )
    assert by_interval.bed(machine, dataset="giab_trio", sample_id="HG003") == (
        machine.interval("fixture_regions")
    )
    assert by_field.as_record() == {"sample_field": "noinconsistent_bed"}
    assert by_interval.as_record() == {"interval": "fixture_regions"}


def test_a_region_source_names_exactly_one_source() -> None:
    from snp_pipeline.project_config import RegionSource

    for arguments in ({}, {"sample_field": "a", "interval": "b"}):
        with pytest.raises(InputValidationError) as raised:
            RegionSource(**arguments)
        assert raised.value.code == "REGION_SOURCE_INVALID"


def test_a_region_source_that_resolves_to_nothing_says_which_field(machine) -> None:
    from snp_pipeline.project_config import RegionSource

    with pytest.raises(InputValidationError) as raised:
        RegionSource(sample_field="ssr_bed").bed(machine, dataset="giab_trio", sample_id="HG002")
    assert raised.value.code == "MACHINE_CONFIG_SAMPLE_FIELD_MISSING"
    assert "ssr_bed" in str(raised.value)

    with pytest.raises(InputValidationError) as raised:
        RegionSource(interval="nowhere").bed(machine, dataset="giab_trio", sample_id="HG002")
    assert raised.value.code == "MACHINE_CONFIG_INTERVAL_UNKNOWN"


@pytest.mark.parametrize(
    "value",
    ["confident_bed", {}, {"sample_field": "a", "interval": "b"}, {"field": "a"},
     {"sample_field": ""}, {"interval": 3}],
)
def test_a_region_source_is_read_from_a_mapping_with_one_key(value) -> None:
    from snp_pipeline.project_config import parse_region_source

    def fail(message: str, field: str) -> InputValidationError:
        return InputValidationError(message, code="FIXTURE", context={"field": field})

    with pytest.raises(InputValidationError) as raised:
        parse_region_source(value, key="loci_regions", fail=fail)

    assert "loci_regions" in str(raised.value)


# -- a reference's build -----------------------------------------------------------------


def _with_references(tmp_path: Path, references: str) -> Path:
    config = tmp_path / "machine.local.yaml"
    config.write_text(
        "machine:\n  id: build-box\nreferences:\n" + references, encoding="utf-8"
    )
    return config


def test_a_reference_declares_its_build_or_says_none(tmp_path: Path) -> None:
    config = _with_references(
        tmp_path,
        "  ref_a:\n    fasta: a.fa\n    build: assembly-7\n  ref_b:\n    fasta: b.fa\n",
    )

    machine = load_machine_config(config)

    assert machine.reference("ref_a").build == "assembly-7"
    assert machine.reference("ref_b").build is None


@pytest.mark.parametrize("build", ['""', "7", "[a]"])
def test_a_build_that_is_not_a_name_is_refused(tmp_path: Path, build: str) -> None:
    config = _with_references(tmp_path, f"  ref_a:\n    fasta: a.fa\n    build: {build}\n")

    with pytest.raises(InputValidationError) as raised:
        load_machine_config(config)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "references.ref_a.build" in str(raised.value)


def test_check_reports_each_reference_s_build(tmp_path: Path, monkeypatch, capsys) -> None:
    from snp_pipeline.project_config import main

    config = _with_references(
        tmp_path,
        "  ref_a:\n    fasta: a.fa\n    build: assembly-7\n  ref_b:\n    fasta: b.fa\n",
    )
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config)]) == 0

    out = capsys.readouterr().out
    assert "builds:     ref_a=assembly-7, ref_b=(not declared)" in out


# --- stratification sources --------------------------------------------------


def _with_stratification_sources(tmp_path: Path, section: str) -> Path:
    config = _write(tmp_path)
    config.write_text(config.read_text() + section)
    return config


def _strata_release(root: Path, rows: str = "a\tGroup/a.bed\nb\tGroup/b.bed.gz\n") -> Path:
    (root / "Group").mkdir(parents=True)
    for line in rows.splitlines():
        if "\t" in line:
            target = root / line.split("\t")[1]
            if ".." not in target.parts:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text("ctgA\t0\t5\n")
    index = root / "index.tsv"
    index.write_text(rows)
    return index


def test_a_machine_declares_its_stratification_sources_with_root_placeholders(
    tmp_path: Path,
) -> None:
    config = load_machine_config(
        _with_stratification_sources(
            tmp_path,
            "stratification_sources:\n  release_one:\n    index: ${source}/strata/index.tsv\n",
        )
    )

    assert config.stratification_source("release_one").index == tmp_path / "strata" / "index.tsv"
    assert ("stratification_sources.release_one.index", tmp_path / "strata" / "index.tsv") in (
        config.declared_inputs()
    )


def test_a_machine_without_stratification_sources_declares_none(tmp_path: Path) -> None:
    config = load_machine_config(_write(tmp_path))

    assert config.stratification_sources == {}
    with pytest.raises(InputValidationError) as raised:
        config.stratification_source("release_one")
    assert raised.value.code == "MACHINE_CONFIG_STRATIFICATION_SOURCE_UNKNOWN"
    assert "(none)" in str(raised.value)


@pytest.mark.parametrize(
    "section",
    [
        "stratification_sources: [a]\n",
        "stratification_sources:\n  one: x.tsv\n",
        "stratification_sources:\n  one: {}\n",
        "stratification_sources:\n  one:\n    index: ''\n",
        "stratification_sources:\n  one:\n    index: x.tsv\n    md5s: y.txt\n",
    ],
)
def test_a_malformed_stratification_source_is_refused_naming_it(
    tmp_path: Path, section: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_machine_config(_with_stratification_sources(tmp_path, section))

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "stratification_sources" in str(raised.value)


def test_check_validates_each_stratification_index(tmp_path: Path, monkeypatch, capsys) -> None:
    from snp_pipeline.project_config import main

    index = _strata_release(tmp_path / "strata")
    config = _with_stratification_sources(
        tmp_path, f"stratification_sources:\n  release_one:\n    index: {index}\n"
    )
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n")
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 0
    assert "release_one: 2 strata" in capsys.readouterr().out

    (tmp_path / "strata" / "Group" / "b.bed.gz").unlink()
    assert main(["--config", str(config), "--check"]) == 2
    error = capsys.readouterr().err
    assert "ERROR [STRATIFICATION_INDEX_FILE_MISSING]" in error
    assert "b.bed.gz" in error


@pytest.mark.parametrize(
    ("rows", "code"),
    [
        ("a\tGroup/a.bed\na\tGroup/b.bed\n", "STRATIFICATION_INDEX_DUPLICATE_ID"),
        ("a\tGroup/a.bed\tthird\n", "STRATIFICATION_INDEX_INVALID"),
    ],
)
def test_check_refuses_an_index_hap_py_would_misread(
    tmp_path: Path, monkeypatch, capsys, rows: str, code: str
) -> None:
    from snp_pipeline.project_config import main

    index = _strata_release(tmp_path / "strata", rows)
    config = _with_stratification_sources(
        tmp_path, f"stratification_sources:\n  release_one:\n    index: {index}\n"
    )
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n")
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 2
    assert f"ERROR [{code}]" in capsys.readouterr().err


def test_an_absent_stratification_index_is_a_missing_input(tmp_path: Path) -> None:
    config = load_machine_config(
        _with_stratification_sources(
            tmp_path, f"stratification_sources:\n  one:\n    index: {tmp_path / 'absent.tsv'}\n"
        )
    )

    with pytest.raises(InputValidationError) as raised:
        config.require_existing()

    assert raised.value.code == "MACHINE_CONFIG_INPUT_MISSING"
    assert "stratification_sources.one.index" in str(raised.value)


def test_the_example_documents_the_stratification_sources_section(tmp_path: Path) -> None:
    """Commented out, so a copied example declares none; uncommented, it loads."""
    example = Path(__file__).resolve().parents[1] / "config" / "machine.example.yaml"
    text = example.read_text(encoding="utf-8")

    assert load_machine_config(example).stratification_sources == {}
    lines = text.splitlines()
    start = lines.index("# stratification_sources:")
    end = start + 1
    while lines[end].startswith("#   "):
        end += 1
    lines[start:end] = [line[2:] for line in lines[start:end]]
    uncommented = "\n".join(lines) + "\n"
    copy = tmp_path / "machine.yaml"
    copy.write_text(uncommented, encoding="utf-8")

    source = load_machine_config(copy).stratification_source("example_strata")
    assert source.reference == "grch38_giab"
    assert source.reference in load_machine_config(copy).references


def test_a_stratification_source_may_name_its_reference(tmp_path: Path) -> None:
    config = load_machine_config(
        _with_stratification_sources(
            tmp_path,
            "stratification_sources:\n  one:\n    index: x.tsv\n    reference: ref_a\n",
        )
    )

    assert config.stratification_source("one").reference == "ref_a"


@pytest.mark.parametrize("value", ["''", "[a]", "3"])
def test_a_stratification_source_reference_that_is_not_a_name_is_refused(
    tmp_path: Path, value: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_machine_config(
            _with_stratification_sources(
                tmp_path,
                f"stratification_sources:\n  one:\n    index: x.tsv\n    reference: {value}\n",
            )
        )

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
    assert "stratification_sources.one.reference" in str(raised.value)


def test_check_refuses_a_stratification_source_of_an_undeclared_reference(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    from snp_pipeline.project_config import main

    index = _strata_release(tmp_path / "strata")
    config = _with_stratification_sources(
        tmp_path,
        f"stratification_sources:\n  release_one:\n    index: {index}\n"
        "    reference: no_such_reference\n",
    )
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n")
    monkeypatch.chdir(tmp_path)

    assert main(["--config", str(config), "--check"]) == 2
    error = capsys.readouterr().err
    assert "ERROR [MACHINE_CONFIG_REFERENCE_UNKNOWN]" in error
    assert "stratification_sources.release_one.reference" in error


@pytest.mark.parametrize("name", ["regions.bed.gz", "regions.bed", "regions.bgz"])
def test_a_gzip_region_file_has_the_extent_of_its_text(tmp_path: Path, name: str) -> None:
    """A release may ship .bed.gz: its extent is that of the text inside, found by
    the gzip magic, not the name; its pin is the sha256 of the file as stored."""
    import gzip
    import hashlib

    from snp_pipeline.project_config import region_extent, region_pin

    text = "# header\nctgA\t0\t100\nctgA\t200\t250\n\nctgB\t5\t10\n"
    plain = tmp_path / "plain.bed"
    plain.write_text(text, encoding="utf-8")
    packed = tmp_path / name
    packed.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))

    assert region_extent(packed) == region_extent(plain) == {
        "intervals": 3,
        "contigs": 2,
        "bases": 155,
    }
    assert region_pin(packed)["sha256"] == hashlib.sha256(packed.read_bytes()).hexdigest()
    assert region_pin(packed)["sha256"] != region_pin(plain)["sha256"]
