"""A new study is made from the toolkit's template, beside the toolkit.

A study names this toolkit as an editable path dependency,
``../snp_caller_benchmark``, and the development container mounts the toolkit
at ``/snp_caller_benchmark`` for that path to resolve from /workspace. So a
study only works beside a toolkit checkout of that name, and the helper refuses
any other layout rather than writing a study whose first ``uv sync`` fails.

The end-to-end test makes a study from nothing, in a temporary directory, and
passes ``project_config --check`` in it with a real, tiny configuration. The
part that needs ``uv`` -- locking and syncing the study's environment -- runs
offline from uv's cache when it can, online when the network is there, and is
skipped otherwise: the suite runs on an empty tree, with no network promised.
"""

from __future__ import annotations

import ast
import hashlib
import os
import shutil
import socket
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest
import yaml

from snp_pipeline import new_study
from snp_pipeline.errors import InputValidationError

ROOT = Path(__file__).resolve().parents[1]
TOOLKIT_NAME = "snp_caller_benchmark"
WRAPPER = Path("scripts") / "new_study.sh"
# Variables that would point a subprocess at another environment than the one
# it is meant to make or use. UV_PROJECT_ENVIRONMENT is set in the development
# container, where `uv sync` would otherwise install into the image's venv.
_LEAKY_ENVIRONMENT = (
    "PYTHONPATH",
    "VIRTUAL_ENV",
    "UV_PROJECT_ENVIRONMENT",
    "SNP_PIPELINE_CONFIG",
    "SNP_PIPELINE_WORKSPACE_ROOT",
)


def _clean_environment(**extra: str) -> dict[str, str]:
    env = {key: value for key, value in os.environ.items() if key not in _LEAKY_ENVIRONMENT}
    env.update(extra)
    return env


@pytest.fixture
def parent(tmp_path: Path) -> Path:
    """A directory holding this toolkit under the name a study expects."""
    (tmp_path / TOOLKIT_NAME).symlink_to(ROOT, target_is_directory=True)
    return tmp_path


# --- the template -----------------------------------------------------------


def test_the_template_pins_the_python_the_toolkit_pins() -> None:
    """uv refuses an editable path dependency whose requires-python the project
    does not satisfy, so the two pins must be one."""
    toolkit = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    template = tomllib.loads(
        (ROOT / "templates" / "study" / "pyproject.toml").read_text(encoding="utf-8")
    )

    assert template["project"]["requires-python"] == toolkit["project"]["requires-python"]


def test_the_template_names_the_pinned_python_for_uv_to_find() -> None:
    """uv 0.4 finds no interpreter for `==3.13.12` on the system path, though it
    finds one for `3.13.12`: .python-version is what it looks for first."""
    toolkit = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    pinned = toolkit["project"]["requires-python"]
    named = (ROOT / "templates" / "study" / ".python-version").read_text(encoding="utf-8")

    assert pinned.startswith("==")
    assert named.strip() == pinned.removeprefix("==")


def test_the_template_names_the_toolkit_as_its_editable_sibling() -> None:
    template = tomllib.loads(
        (ROOT / "templates" / "study" / "pyproject.toml").read_text(encoding="utf-8")
    )
    toolkit = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    distribution = toolkit["project"]["name"]

    assert template["project"]["dependencies"] == [distribution]
    assert template["tool"]["uv"]["sources"][distribution] == {
        "path": f"../{TOOLKIT_NAME}",
        "editable": True,
    }
    # A study is not a package: nothing in it is built or installed.
    assert template["tool"]["uv"]["package"] is False


def test_the_template_ignores_data_and_machine_configuration() -> None:
    lines = set(
        (ROOT / "templates" / "study" / ".gitignore").read_text(encoding="utf-8").splitlines()
    )

    for entry in ("source/", "data/", "results/", "config/*.local.yaml", ".venv/"):
        assert entry in lines, entry


def test_the_template_interval_manifest_pins_nothing() -> None:
    manifest = yaml.safe_load(
        (ROOT / "templates" / "study" / "config" / "intervals.manifest.yaml").read_text(
            encoding="utf-8"
        )
    )

    assert manifest == {"intervals": {}}


def test_the_helper_needs_nothing_but_the_standard_library() -> None:
    """It runs before the study has an environment, with whatever python3 the
    machine has: it may import the standard library and the toolkit's errors."""
    tree = ast.parse((ROOT / "src" / "snp_pipeline" / "new_study.py").read_text())
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)

    foreign = {
        name
        for name in imported
        if name.split(".")[0] not in sys.stdlib_module_names
        and name not in {"snp_pipeline.errors"}
    }
    assert foreign == set()


# --- instantiating it -------------------------------------------------------


def test_a_study_is_made_from_the_template(parent: Path) -> None:
    target = parent / "my_study"

    created = new_study.instantiate(target)

    assert {path.relative_to(target).as_posix() for path in created} == {
        ".gitignore",
        ".python-version",
        "CLAUDE.md",
        "README.md",
        "pyproject.toml",
        "config/intervals.manifest.yaml",
        "config/machine.local.yaml",
        "scripts/.gitkeep",
    }
    pyproject = tomllib.loads((target / "pyproject.toml").read_text(encoding="utf-8"))
    assert pyproject["project"]["name"] == "my_study"
    assert "{{" not in (target / "README.md").read_text(encoding="utf-8")
    assert "my_study" in (target / "README.md").read_text(encoding="utf-8")
    # The machine configuration starts as the toolkit's example, to be edited.
    assert (target / "config" / "machine.local.yaml").read_bytes() == (
        ROOT / "config" / "machine.example.yaml"
    ).read_bytes()
    assert [path.name for path in (target / "scripts").iterdir()] == [".gitkeep"]


def test_caches_a_tool_left_in_the_template_are_not_copied(tmp_path: Path) -> None:
    toolkit = tmp_path / "toolkit"
    shutil.copytree(ROOT / "templates", toolkit / "templates")
    (toolkit / "config").mkdir()
    shutil.copy(ROOT / "config" / "machine.example.yaml", toolkit / "config")
    for cache in (".ruff_cache", "scripts/__pycache__"):
        (toolkit / "templates" / "study" / cache).mkdir(parents=True)
        (toolkit / "templates" / "study" / cache / "stale").write_text("x\n")
    (tmp_path / TOOLKIT_NAME).symlink_to(toolkit, target_is_directory=True)

    target = tmp_path / "my_study"
    created = new_study.instantiate(target, toolkit=toolkit)

    names = {path.relative_to(target).as_posix() for path in created}
    assert not [name for name in names if "cache" in name], names
    assert "pyproject.toml" in names


def test_an_existing_empty_directory_is_used(parent: Path) -> None:
    target = parent / "my_study"
    target.mkdir()

    new_study.instantiate(target)

    assert (target / "pyproject.toml").is_file()


def test_a_non_empty_directory_is_refused_and_left_alone(parent: Path) -> None:
    target = parent / "my_study"
    target.mkdir()
    (target / "notes.txt").write_text("mine\n")

    with pytest.raises(InputValidationError) as raised:
        new_study.instantiate(target)

    assert raised.value.code == "NEW_STUDY_TARGET_NOT_EMPTY"
    assert sorted(path.name for path in target.iterdir()) == ["notes.txt"]


def test_a_file_in_the_way_is_refused(parent: Path) -> None:
    target = parent / "my_study"
    target.write_text("not a directory\n")

    with pytest.raises(InputValidationError) as raised:
        new_study.instantiate(target)

    assert raised.value.code == "NEW_STUDY_TARGET_NOT_EMPTY"


def test_a_study_away_from_the_toolkit_is_refused_naming_the_layout(tmp_path: Path) -> None:
    target = tmp_path / "my_study"

    with pytest.raises(InputValidationError) as raised:
        new_study.instantiate(target)

    assert raised.value.code == "NEW_STUDY_TOOLKIT_NOT_BESIDE"
    message = str(raised.value)
    assert f"{tmp_path / TOOLKIT_NAME}" in message
    assert f"../{TOOLKIT_NAME}" in message
    assert not target.exists()


def test_another_checkout_beside_the_study_is_refused(tmp_path: Path) -> None:
    """A sibling of the right name that is not this toolkit would be what the
    study's lock binds to, while this toolkit wrote the study."""
    (tmp_path / TOOLKIT_NAME).mkdir()

    with pytest.raises(InputValidationError) as raised:
        new_study.instantiate(tmp_path / "my_study")

    assert raised.value.code == "NEW_STUDY_TOOLKIT_NOT_BESIDE"
    assert str(ROOT) in str(raised.value)


@pytest.mark.parametrize("name", ["my study", "-study", "study.", TOOLKIT_NAME.replace("_", "-")])
def test_a_name_uv_cannot_take_is_refused(parent: Path, name: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        new_study.instantiate(parent / name)

    assert raised.value.code == "NEW_STUDY_NAME_INVALID"


def test_the_cli_prints_the_next_steps(parent: Path, capsys) -> None:
    target = parent / "my_study"

    assert new_study.main([str(target)]) == 0

    out = capsys.readouterr().out
    for step in (
        "uv lock",
        "uv sync",
        "config/machine.local.yaml",
        "config/intervals.manifest.yaml",
        "python -m snp_pipeline.project_config --check",
        "container.sh up",
    ):
        assert step in out, step


def test_the_cli_reports_a_refusal_without_a_traceback(tmp_path: Path, capsys) -> None:
    assert new_study.main([str(tmp_path / "my_study")]) == 2

    err = capsys.readouterr().err
    assert err.startswith("ERROR [NEW_STUDY_TOOLKIT_NOT_BESIDE] ")


# --- end to end ---------------------------------------------------------------

_FASTA = ">chr1\nACGTACGTACGTACGTACGT\nACGTACGTAC\n"
_FAI = "chr1\t30\t6\t20\t21\n"
_BED = "chr1\t2\t12\nchr1\t15\t25\n"
_VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=30>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\n"
    "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
)
_MACHINE = """\
machine:
  id: bootstrap-test
roots:
  source: source
  data: data
  results: results
references:
  tiny:
    fasta: "${source}/tiny.fa"
intervals:
  tiny_regions: "${source}/tiny.bed"
datasets:
  tiny_cohort:
    reference: tiny
    samples:
      CHILD:
        confident_bed: "${source}/tiny.bed"
        truth_vcf: "${source}/CHILD.truth.vcf"
"""


def _make_study(parent: Path) -> Path:
    """Instantiate the template through the shell helper, as a user would."""
    target = parent / "my_study"
    completed = subprocess.run(
        ["bash", str(parent / TOOLKIT_NAME / WRAPPER), str(target)],
        env=_clean_environment(SNP_PIPELINE_NEW_STUDY_PYTHON=sys.executable),
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "Next steps" in completed.stdout
    return target


def _configure(study: Path) -> None:
    """A tiny but real configuration: a reference, a pinned BED and a truth set."""
    source = study / "source"
    source.mkdir()
    (source / "tiny.fa").write_text(_FASTA)
    (source / "tiny.fa.fai").write_text(_FAI)
    (source / "tiny.bed").write_text(_BED)
    (source / "CHILD.truth.vcf").write_text(_VCF)
    (study / "config" / "machine.local.yaml").write_text(_MACHINE)
    manifest = study / "config" / "intervals.manifest.yaml"
    pinned = yaml.safe_load(manifest.read_text())
    pinned["intervals"]["tiny_regions"] = {
        "sha256": hashlib.sha256(_BED.encode()).hexdigest(),
        "intervals": 2,
        "contigs": 1,
        "bases": 20,
    }
    manifest.write_text(yaml.safe_dump(pinned, sort_keys=True))


def _check(study: Path, python: Path | str) -> subprocess.CompletedProcess[str]:
    extra = {}
    if python == sys.executable:
        # The interpreter running this suite, importing the toolkit the way
        # the study's environment does: through ../snp_caller_benchmark.
        extra["PYTHONPATH"] = str(study.parent / TOOLKIT_NAME / "src")
    return subprocess.run(
        [str(python), "-m", "snp_pipeline.project_config", "--check"],
        cwd=study,
        env=_clean_environment(**extra),
        capture_output=True,
        text=True,
        check=False,
    )


def test_a_new_study_passes_the_machine_check_once_configured(parent: Path) -> None:
    study = _make_study(parent)

    # Fresh, it carries the toolkit's example, whose inputs this machine lacks:
    # the check says which, with a code, and no traceback.
    fresh = _check(study, sys.executable)
    assert fresh.returncode == 2
    assert fresh.stderr.startswith("ERROR [MACHINE_CONFIG_INPUT_MISSING] ")
    assert "Traceback" not in fresh.stderr

    _configure(study)
    configured = _check(study, sys.executable)
    assert configured.returncode == 0, configured.stderr
    assert "OK: 4 declared inputs present, regions match" in configured.stdout

    # The pin is live: a changed BED is a different experiment.
    (study / "source" / "tiny.bed").write_text(_BED + "chr1\t26\t28\n")
    changed = _check(study, sys.executable)
    assert changed.returncode == 2
    assert changed.stderr.startswith("ERROR [INTERVAL_CHECKSUM_MISMATCH] ")


def _uv() -> str | None:
    return shutil.which("uv")


def _network() -> bool:
    try:
        with socket.create_connection(("pypi.org", 443), timeout=3):
            return True
    except OSError:
        return False


def _uv_run(arguments: list[str], study: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [_uv(), *arguments],  # type: ignore[list-item]
        cwd=study,
        env=_clean_environment(),
        capture_output=True,
        text=True,
        check=False,
        timeout=900,
    )


@pytest.mark.skipif(_uv() is None, reason="uv is not installed")
def test_a_new_study_locks_syncs_and_checks_with_uv(parent: Path) -> None:
    """The study's own environment: `uv lock`, `uv sync --frozen` as the
    container's entrypoint runs it, and the check from that environment.

    Offline from uv's cache when the cache holds every package; online when it
    does not and the network is there; skipped when neither.
    """
    study = _make_study(parent)
    _configure(study)

    # Offline first: uv's cache may hold every package. What it lacks, the
    # network supplies, if there is one.
    steps = (["lock"], ["sync", "--frozen"])
    failed = None
    for step in steps:
        completed = _uv_run([*step, "--offline"], study)
        if completed.returncode != 0:
            failed = completed
            break
    if failed is not None:
        if not _network():
            pytest.skip(
                "uv needs the network, or a uv cache holding every package, to lock "
                f"and sync a study; neither is available:\n{failed.stderr}"
            )
        for step in steps:
            completed = _uv_run(step, study)
            assert completed.returncode == 0, completed.stderr

    python = study / ".venv" / "bin" / "python"
    imported = subprocess.run(
        [str(python), "-c", "import snp_pipeline, sys; sys.stdout.write(snp_pipeline.__file__)"],
        cwd=study,
        env=_clean_environment(),
        capture_output=True,
        text=True,
        check=False,
    )
    assert imported.returncode == 0, imported.stderr
    assert Path(imported.stdout).resolve().is_relative_to(ROOT / "src")

    checked = _check(study, python)
    assert checked.returncode == 0, checked.stderr
    assert "OK: 4 declared inputs present, regions match" in checked.stdout
