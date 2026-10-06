"""Every dashboard page takes its root the same way: its own variable when set,
else its directory under the machine configuration's `roots.results`.

The unit tests pin the rule. The rendered ones pin that each page follows it:
a page is exported against a machine configuration whose results root is one
directory and, when its variable is set, against another, and the page has to
name the one it was meant to read. A page that still read `results/...`
relative to its working directory names neither.

Nothing here needs data: the results roots are empty temporary directories.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from snp_pipeline import project_config
from snp_pipeline.reporting import dashboard_roots
from snp_pipeline.reporting.dashboard_roots import (
    PAGE_ROOTS,
    POPULATION_ROOT_ENV,
    REPEATABILITY_ROOT_ENV,
    SSR_ROOT_ENV,
    TRIO_BENCHMARK_ROOT_ENV,
    dashboard_root,
)
from snp_pipeline.reporting.ssr_dashboard_tables import ssr_dashboard_root

TOOLKIT = Path(__file__).resolve().parents[1]


def _machine(tmp_path: Path, results: Path) -> Path:
    path = tmp_path / "machine.yaml"
    path.write_text(
        "machine:\n  id: roots\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {results}\n",
        encoding="utf-8",
    )
    return path


@pytest.fixture()
def configured(tmp_path: Path, monkeypatch) -> Path:
    results = tmp_path / "configured_results"
    monkeypatch.setenv(project_config.CONFIG_ENV_VAR, str(_machine(tmp_path, results)))
    project_config.reset_cache()
    yield results
    project_config.reset_cache()


def test_every_page_variable_has_its_own_directory() -> None:
    assert PAGE_ROOTS == {
        "GIAB_TRIO_BENCHMARK_ROOT": ("trio_benchmark",),
        "GIAB_REPEATABILITY_ROOT": ("repeatability",),
        "IBS_DASHBOARD_ROOT": ("ibs_population_benchmark",),
        "SSR_DASHBOARD_ROOT": ("ssr_benchmark",),
    }


@pytest.mark.parametrize("variable", sorted(PAGE_ROOTS))
def test_unset_the_root_is_the_pages_directory_under_the_configured_results(
    variable: str, configured: Path
) -> None:
    assert dashboard_root(variable, {}) == configured.joinpath(*PAGE_ROOTS[variable])


@pytest.mark.parametrize("variable", sorted(PAGE_ROOTS))
def test_set_the_variable_names_the_root_as_given(variable: str, configured: Path) -> None:
    # Relative stays relative: it is read against the working directory, the
    # study the launcher mounts, and not against the results root.
    assert dashboard_root(variable, {variable: "baselines/old/x"}) == Path("baselines/old/x")


@pytest.mark.parametrize("variable", sorted(PAGE_ROOTS))
def test_an_empty_variable_is_unset(variable: str, configured: Path) -> None:
    assert dashboard_root(variable, {variable: ""}) == configured.joinpath(*PAGE_ROOTS[variable])


def test_one_pages_variable_does_not_move_another(configured: Path) -> None:
    environ = {TRIO_BENCHMARK_ROOT_ENV: "elsewhere"}
    assert dashboard_roots.repeatability_root(environ) == configured / "repeatability"
    assert dashboard_roots.population_root(environ) == configured / "ibs_population_benchmark"
    assert dashboard_roots.ssr_root(environ) == configured / "ssr_benchmark"
    assert dashboard_roots.trio_tables_root(environ) == Path("elsewhere/tables")


def test_the_ssr_page_takes_its_root_by_the_same_rule(configured: Path) -> None:
    assert ssr_dashboard_root({}) == configured / "ssr_benchmark"
    assert ssr_dashboard_root({SSR_ROOT_ENV: "a/b"}) == Path("a/b")


def test_without_a_configuration_an_unset_root_says_how_to_make_one(
    tmp_path: Path, monkeypatch
) -> None:
    from snp_pipeline.errors import InputValidationError

    monkeypatch.delenv(project_config.CONFIG_ENV_VAR, raising=False)
    monkeypatch.chdir(tmp_path)
    project_config.reset_cache()
    try:
        with pytest.raises(InputValidationError) as raised:
            dashboard_root(POPULATION_ROOT_ENV, {})
        assert raised.value.code == "MACHINE_CONFIG_MISSING"
        # A set variable needs no configuration.
        assert dashboard_root(POPULATION_ROOT_ENV, {POPULATION_ROOT_ENV: "p"}) == Path("p")
    finally:
        project_config.reset_cache()


def test_the_command_line_prints_a_path_under_the_configured_results(
    tmp_path: Path,
) -> None:
    results = tmp_path / "configured_results"
    env = {key: value for key, value in os.environ.items() if key != "PYTHONPATH"}
    env["PYTHONPATH"] = str(TOOLKIT / "src")
    env[project_config.CONFIG_ENV_VAR] = str(_machine(tmp_path, results))
    completed = subprocess.run(
        [sys.executable, "-m", "snp_pipeline.reporting.dashboard_roots", "trio_benchmark", "x.html"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == str(results / "trio_benchmark" / "x.html")

    env.pop(project_config.CONFIG_ENV_VAR)
    completed = subprocess.run(
        [sys.executable, "-m", "snp_pipeline.reporting.dashboard_roots"],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode != 0
    assert completed.stderr.startswith("ERROR [MACHINE_CONFIG_MISSING]")


# -- rendered pages -----------------------------------------------------------------------------

# Each page, the variable it reads its root from, and what it reads under it.
# The page names the directory it read in its empty state, which is what these
# tests look for: a unique directory name for the configured results root and
# another for the variable's.
PAGES = (
    ("trio_dashboard.py", TRIO_BENCHMARK_ROOT_ENV),
    ("trio_summary_dashboard.py", TRIO_BENCHMARK_ROOT_ENV),
    ("mendelian_dashboard.py", TRIO_BENCHMARK_ROOT_ENV),
    ("caller_version_dashboard.py", TRIO_BENCHMARK_ROOT_ENV),
    ("repeatability_dashboard.py", REPEATABILITY_ROOT_ENV),
    ("population_dashboard.py", POPULATION_ROOT_ENV),
    ("ssr_dashboard.py", SSR_ROOT_ENV),
)
CONFIGURED_MARK = "configured_root_q7"
VARIABLE_MARK = "variable_root_k3"


def _export(notebook: str, tmp_path: Path, environment: dict[str, str]) -> str:
    output = tmp_path / f"{Path(notebook).stem}.html"
    env = {
        key: value
        for key, value in os.environ.items()
        if key != "PYTHONPATH" and key not in PAGE_ROOTS
    }
    env.update(
        {
            "PYTHONPATH": str(TOOLKIT / "src"),
            project_config.CONFIG_ENV_VAR: str(_machine(tmp_path, tmp_path / CONFIGURED_MARK)),
            **environment,
        }
    )
    subprocess.run(
        [
            sys.executable, "-m", "marimo", "export", "html", "--no-include-code", "--force",
            "--output", str(output), str(TOOLKIT / "marimo" / notebook),
        ],
        cwd=tmp_path,
        env=env,
        check=True,
        capture_output=True,
        timeout=300,
    )
    return output.read_text(encoding="utf-8")


@pytest.mark.parametrize(("notebook", "variable"), PAGES)
def test_each_page_reads_the_configured_results_root(
    notebook: str, variable: str, tmp_path: Path
) -> None:
    page = _export(notebook, tmp_path, {})
    assert CONFIGURED_MARK in page
    assert VARIABLE_MARK not in page


@pytest.mark.parametrize(("notebook", "variable"), PAGES)
def test_each_page_reads_its_variable_before_the_configuration(
    notebook: str, variable: str, tmp_path: Path
) -> None:
    page = _export(notebook, tmp_path, {variable: str(tmp_path / VARIABLE_MARK)})
    assert VARIABLE_MARK in page
    assert CONFIGURED_MARK not in page
