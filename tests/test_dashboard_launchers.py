"""What the single-dashboard launchers mount, and where they look for the
notebooks.

`run_repeatability_dashboard.sh`, `run_mendelian_dashboard.sh`,
`run_caller_version_dashboard.sh`, `run_population_dashboard.sh`,
`run_ssr_dashboard.sh` and `run_contig_dashboard.sh` follow the convention of `run_trio_dashboards.sh` (tested in
`test_trio_dashboard_launcher.py`): the dashboards read `results/...` relative
to their working directory, so what is mounted at /workspace has to be the study
that holds those results, selected by `SNP_PIPELINE_WORKSPACE_ROOT`, and not the
toolkit the script happens to sit in.

Each launcher is executed with a stub `podman` first on PATH, which records the
arguments it was handed. The test needs no data -- only the scripts and empty
temporary directories -- so it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import unittest
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
PROJECT_ROOT = SCRIPTS.parent

STUB_PODMAN = """#!/usr/bin/env bash
{
  for arg in "$@"; do
    printf '%s\\n' "$arg"
  done
  printf 'END-OF-INVOCATION\\n'
} >> "$PODMAN_ARGS_LOG"
"""


@dataclass(frozen=True)
class Launcher:
    script: str
    container: str
    port: str
    port_variable: str
    notebook: str
    # The variables the page reads, which the container would not see unless
    # the launcher passed them on: exact names, or a prefix ending in `_`.
    forwarded: tuple[str, ...]


LAUNCHERS = (
    Launcher(
        script="run_repeatability_dashboard.sh",
        container="giab-marimo-repeatability",
        port="2721",
        port_variable="SNP_PIPELINE_REPEATABILITY_DASHBOARD_PORT",
        notebook="marimo/repeatability_dashboard.py",
        forwarded=("GIAB_REPEATABILITY_ROOT",),
    ),
    Launcher(
        script="run_mendelian_dashboard.sh",
        container="giab-marimo-mendelian",
        port="2720",
        port_variable="SNP_PIPELINE_MENDELIAN_DASHBOARD_PORT",
        notebook="marimo/mendelian_dashboard.py",
        forwarded=("GIAB_TRIO_BENCHMARK_ROOT",),
    ),
    Launcher(
        script="run_caller_version_dashboard.sh",
        container="giab-marimo-caller-version",
        port="2723",
        port_variable="SNP_PIPELINE_CALLER_VERSION_DASHBOARD_PORT",
        notebook="marimo/caller_version_dashboard.py",
        forwarded=("GIAB_TRIO_BENCHMARK_ROOT",),
    ),
    # The IBS page. Its container name and port are the ones the study's
    # launcher used before the repositories were split, so a machine that still
    # has that container gets it replaced rather than a second one beside it.
    Launcher(
        script="run_population_dashboard.sh",
        container="giab-marimo-ibs",
        port="2722",
        port_variable="SNP_PIPELINE_POPULATION_DASHBOARD_PORT",
        notebook="marimo/population_dashboard.py",
        forwarded=("IBS_DASHBOARD_",),
    ),
    # The two pages that used to be served by hand, on the container names and
    # ports that hand-run convention used.
    Launcher(
        script="run_ssr_dashboard.sh",
        container="giab-marimo-ssr",
        port="2724",
        port_variable="SNP_PIPELINE_SSR_DASHBOARD_PORT",
        notebook="marimo/ssr_dashboard.py",
        forwarded=("SSR_DASHBOARD_",),
    ),
    Launcher(
        script="run_contig_dashboard.sh",
        container="giab-marimo-contig",
        port="2725",
        port_variable="SNP_PIPELINE_CONTIG_DASHBOARD_PORT",
        notebook="marimo/contig_compatibility_dashboard.py",
        forwarded=("CONTIG_DASHBOARD_",),
    ),
)
POPULATION = LAUNCHERS[3]
# Every variable any page reads, so a test starts from an environment that
# sets none of them whatever the shell running the suite exports.
PAGE_VARIABLE_PREFIXES = (
    "IBS_DASHBOARD_",
    "SSR_DASHBOARD_",
    "CONTIG_DASHBOARD_",
    "GIAB_REPEATABILITY_ROOT",
    "GIAB_TRIO_BENCHMARK_ROOT",
    "GIAB_SAMPLE_ID",
    "GIAB_REFERENCE_CALLER",
)


def _example_value(forwarded: str) -> tuple[str, str]:
    """A variable a page reads, set to a value with a space in it."""
    name = f"{forwarded}ROOT" if forwarded.endswith("_") else forwarded
    return name, "baselines/old caller/x"


class DashboardLaunchersTest(unittest.TestCase):
    def _run(
        self, launcher: Launcher, environment: dict[str, str]
    ) -> tuple[list[list[str]], str]:
        with TemporaryDirectory() as tmp:
            bin_dir = Path(tmp) / "bin"
            bin_dir.mkdir()
            stub = bin_dir / "podman"
            stub.write_text(STUB_PODMAN, encoding="utf-8")
            stub.chmod(0o755)
            log = Path(tmp) / "podman.args"
            log.touch()

            env = {
                name: value
                for name, value in os.environ.items()
                if not name.startswith(PAGE_VARIABLE_PREFIXES)
            }
            env.pop("SNP_PIPELINE_WORKSPACE_ROOT", None)
            env.pop("SNP_PIPELINE_DASHBOARD_CONFIG", None)
            env.pop(launcher.port_variable, None)
            env.update(environment)
            env["PODMAN_ARGS_LOG"] = str(log)
            env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
            # Keep the launcher off `hostname -I`, which is not portable and is
            # not what this test is about.
            env.setdefault("GIAB_DASHBOARD_HOST", "127.0.0.1")

            completed = subprocess.run(
                [shutil.which("bash") or "bash", str(SCRIPTS / launcher.script)],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                completed.returncode,
                0,
                msg=f"{launcher.script} failed: {completed.stderr}",
            )

            invocations: list[list[str]] = []
            current: list[str] = []
            for line in log.read_text(encoding="utf-8").splitlines():
                if line == "END-OF-INVOCATION":
                    invocations.append(current)
                    current = []
                else:
                    current.append(line)
            runs = [args for args in invocations if args[:1] == ["run"]]
            return runs, completed.stdout

    @staticmethod
    def _mounts(args: list[str]) -> list[str]:
        return [
            args[index + 1]
            for index, value in enumerate(args)
            if value in ("-v", "--volume")
        ]

    @staticmethod
    def _notebook(args: list[str]) -> str:
        return args[args.index("run", args.index("marimo")) + 1]

    @staticmethod
    def _environment(args: list[str]) -> list[str]:
        return [
            args[index + 1]
            for index, value in enumerate(args[: args.index("marimo")])
            if value in ("-e", "--env")
        ]

    def test_defaults_to_this_repository_as_the_workspace(self) -> None:
        for launcher in LAUNCHERS:
            with self.subTest(launcher.script):
                runs, stdout = self._run(launcher, {})

                self.assertEqual(len(runs), 1)
                (args,) = runs
                self.assertEqual(self._mounts(args), [f"{PROJECT_ROOT}:/workspace"])
                self.assertEqual(self._notebook(args), f"/workspace/{launcher.notebook}")
                self.assertIn(f"Mounted at /workspace: {PROJECT_ROOT}", stdout)

    def test_workspace_override_mounts_the_study_and_keeps_the_notebooks(self) -> None:
        toolkit_mount = f"/{PROJECT_ROOT.name}"
        for launcher in LAUNCHERS:
            with self.subTest(launcher.script), TemporaryDirectory() as study:
                study_root = Path(study).resolve()
                runs, stdout = self._run(
                    launcher, {"SNP_PIPELINE_WORKSPACE_ROOT": str(study_root)}
                )

                self.assertEqual(len(runs), 1)
                (args,) = runs
                self.assertEqual(
                    self._mounts(args),
                    [
                        f"{study_root}:/workspace",
                        f"{PROJECT_ROOT}:{toolkit_mount}",
                    ],
                )
                # The tables the dashboards read are relative to the working
                # directory, which stays the study.
                self.assertEqual(args[args.index("-w") + 1], "/workspace")
                # The notebooks are not in the study, so they are named in the
                # repository that does carry them.
                self.assertEqual(
                    self._notebook(args), f"{toolkit_mount}/{launcher.notebook}"
                )
                self.assertIn(f"Mounted at /workspace: {study_root}", stdout)

    def test_runs_the_way_the_trio_launcher_does(self) -> None:
        for launcher in LAUNCHERS:
            with self.subTest(launcher.script):
                (args,), stdout = self._run(launcher, {})

                self.assertEqual(args[args.index("--network") + 1], "host")
                marimo = args.index("marimo")
                self.assertEqual(args[marimo - 3 : marimo], ["uv", "run", "--frozen"])
                self.assertIn("--headless", args)
                self.assertIn("--no-token", args)
                self.assertIn(f"http://127.0.0.1:{launcher.port}", stdout)

    def test_keeps_its_own_container_name_and_port(self) -> None:
        for launcher in LAUNCHERS:
            with self.subTest(launcher.script):
                (args,), _ = self._run(launcher, {})
                self.assertEqual(args[args.index("--name") + 1], launcher.container)
                self.assertEqual(args[args.index("--port") + 1], launcher.port)

                (args,), stdout = self._run(
                    launcher,
                    {launcher.port_variable: "39999", "GIAB_DASHBOARD_HOST": "example.test"},
                )
                self.assertEqual(args[args.index("--port") + 1], "39999")
                self.assertIn("http://example.test:39999", stdout)

    def test_each_launcher_passes_on_the_variables_its_page_reads(self) -> None:
        # A page reads its results root from its own variable, and the
        # container sees none of the host's environment: a launcher that does
        # not pass the variable on serves the configured root while the shell
        # that started it says otherwise. Another page's variables are not
        # passed on, nor is anything else.
        for launcher in LAUNCHERS:
            with self.subTest(launcher.script):
                (args,), _ = self._run(launcher, {})
                self.assertEqual(
                    self._environment(args), ["GIAB_DASHBOARD_HOST=127.0.0.1"]
                )

                own = dict(_example_value(name) for name in launcher.forwarded)
                others = {
                    name: value
                    for other in LAUNCHERS
                    for name, value in (_example_value(n) for n in other.forwarded)
                    if name not in own
                }
                (args,), _ = self._run(
                    launcher, {**own, **others, "NOT_A_DASHBOARD_SETTING": "1"}
                )
                self.assertEqual(
                    sorted(self._environment(args)),
                    sorted(
                        [
                            "GIAB_DASHBOARD_HOST=127.0.0.1",
                            *(f"{name}={value}" for name, value in own.items()),
                        ]
                    ),
                )

    def test_population_dashboard_hands_its_settings_to_the_page(self) -> None:
        # The IBS page reads its results root and its scale bounds from
        # IBS_DASHBOARD_* variables, and reports a retired one that is still
        # exported. In a container it sees none of the host's environment, so
        # the launcher passes on every one that is set -- and nothing else.
        (args,), _ = self._run(POPULATION, {})
        self.assertEqual(self._environment(args), ["GIAB_DASHBOARD_HOST=127.0.0.1"])

        (args,), _ = self._run(
            POPULATION,
            {
                "IBS_DASHBOARD_ROOT": "baselines/old caller/ibs_population_benchmark",
                "IBS_DASHBOARD_DISTANCE_MAX_PAIRS": "500",
                "IBS_DASHBOARD_DISTANCE_MAX_ROWS": "250000",
                "NOT_A_DASHBOARD_SETTING": "1",
            },
        )
        self.assertEqual(
            sorted(self._environment(args)),
            [
                "GIAB_DASHBOARD_HOST=127.0.0.1",
                "IBS_DASHBOARD_DISTANCE_MAX_PAIRS=500",
                "IBS_DASHBOARD_DISTANCE_MAX_ROWS=250000",
                "IBS_DASHBOARD_ROOT=baselines/old caller/ibs_population_benchmark",
            ],
        )


# Every launcher of a page, the trio one (two pages) included.
TRIO = "run_trio_dashboards.sh"
ALL_LAUNCHER_SCRIPTS = (TRIO, *(launcher.script for launcher in LAUNCHERS))
# The launchers' own settings, which a test sets itself or not at all.
LAUNCHER_SETTINGS = (
    "SNP_PIPELINE_CONFIG",
    "SNP_PIPELINE_DASHBOARD_CONFIG",
    "SNP_PIPELINE_HOST_PYTHON",
)


class DashboardDataMountsTest(unittest.TestCase):
    """A page reads results the machine configuration may put on a data disk --
    a results root reached through a link from the study, say -- which a
    container that mounts only the study and the toolkit sees as a dangling
    link. So each launcher also mounts what its page reads, and only that:
    the real path of each directory, read-only at that same path, listed by
    `project_config --page-mounts` -- not the data roots around them, which may
    hold another project's files."""

    def _run_script(
        self,
        script: str,
        study: Path,
        environment: dict[str, str],
        *,
        cwd: Path | None = None,
    ) -> tuple[subprocess.CompletedProcess, list[list[str]]]:
        """Every podman invocation, `rm` included, so a test can tell that
        nothing was replaced."""
        with TemporaryDirectory() as tmp:
            bin_dir = Path(tmp) / "bin"
            bin_dir.mkdir()
            stub = bin_dir / "podman"
            stub.write_text(STUB_PODMAN, encoding="utf-8")
            stub.chmod(0o755)
            log = Path(tmp) / "podman.args"
            log.touch()
            env = {
                name: value
                for name, value in os.environ.items()
                if not name.startswith(PAGE_VARIABLE_PREFIXES)
                and name not in LAUNCHER_SETTINGS
            }
            env.update(
                {
                    "SNP_PIPELINE_WORKSPACE_ROOT": str(study),
                    "SNP_PIPELINE_HOST_PYTHON": sys.executable,
                    "PODMAN_ARGS_LOG": str(log),
                    "PATH": f"{bin_dir}{os.pathsep}{env.get('PATH', '')}",
                    "GIAB_DASHBOARD_HOST": "127.0.0.1",
                    **environment,
                }
            )
            completed = subprocess.run(
                [shutil.which("bash") or "bash", str(SCRIPTS / script)],
                env=env,
                cwd=cwd,
                capture_output=True,
                text=True,
                check=False,
            )
            invocations: list[list[str]] = []
            current: list[str] = []
            for line in log.read_text(encoding="utf-8").splitlines():
                if line == "END-OF-INVOCATION":
                    invocations.append(current)
                    current = []
                else:
                    current.append(line)
            return completed, invocations

    @staticmethod
    def _runs(invocations: list[list[str]]) -> list[list[str]]:
        return [args for args in invocations if args[:1] == ["run"]]

    @staticmethod
    def _study(root: Path, results: str = "results") -> tuple[Path, Path]:
        """A study whose results/ and source/ link into a "disk" beside it,
        which also holds a directory no page may see."""
        study = root / "study"
        disk = root / "disk"
        for directory in (
            study / "config",
            study / "data",
            disk / "runs" / "second",
            disk / "inputs",
            disk / "other_project",
        ):
            directory.mkdir(parents=True)
        (study / "results").symlink_to(disk / "runs")
        (study / "source").symlink_to(disk / "inputs")
        (study / "config" / "machine.local.yaml").write_text(
            "machine:\n  id: dashboards\n"
            f"roots:\n  source: source\n  data: data\n  results: {results}\n",
            encoding="utf-8",
        )
        return study, disk

    def _base(self, study: Path) -> list[str]:
        return [f"{study}:/workspace", f"{PROJECT_ROOT}:/{PROJECT_ROOT.name}"]

    def test_every_launcher_mounts_the_real_path_of_what_its_page_reads(self) -> None:
        for script in ALL_LAUNCHER_SCRIPTS:
            with self.subTest(script), TemporaryDirectory() as tmp:
                study, disk = self._study(Path(tmp).resolve())
                completed, invocations = self._run_script(script, study, {})

                self.assertEqual(completed.returncode, 0, msg=completed.stderr)
                runs = self._runs(invocations)
                self.assertTrue(runs)
                # The results root, or for the contig page the inputs its
                # manifests name; never the disk, nor its other directory.
                read = disk / ("inputs" if script == "run_contig_dashboard.sh" else "runs")
                for args in runs:
                    self.assertEqual(
                        DashboardLaunchersTest._mounts(args),
                        [*self._base(study), f"{read}:{read}:ro"],
                    )
                    # The study's own configuration, the pages' default.
                    self.assertNotIn(
                        "SNP_PIPELINE_CONFIG",
                        " ".join(DashboardLaunchersTest._environment(args)),
                    )
                self.assertIn(f"Data: 1 read-only mount(s) ({read})", completed.stdout)

    def test_a_results_root_inside_the_study_mounts_nothing_more(self) -> None:
        with TemporaryDirectory() as tmp:
            study, _disk = self._study(Path(tmp).resolve(), results="data/results")
            (study / "data" / "results").mkdir()
            completed, invocations = self._run_script(TRIO, study, {})

            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            for args in self._runs(invocations):
                self.assertEqual(DashboardLaunchersTest._mounts(args), self._base(study))
            self.assertIn("Data: no data mounts: what the page reads is in", completed.stdout)

    def test_a_study_without_a_machine_configuration_mounts_no_data(self) -> None:
        with TemporaryDirectory() as tmp:
            study = Path(tmp).resolve()
            completed, invocations = self._run_script(
                TRIO, study, {"SNP_PIPELINE_HOST_PYTHON": str(study / "no_python")}
            )

            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            runs = self._runs(invocations)
            self.assertEqual(len(runs), 2)
            for args in runs:
                self.assertEqual(DashboardLaunchersTest._mounts(args), self._base(study))
            self.assertIn(
                f"Data: no data mounts ({study}/config/machine.local.yaml does not exist)",
                completed.stdout,
            )

    def test_a_second_configuration_is_read_by_the_launcher_and_the_pages(self) -> None:
        with TemporaryDirectory() as tmp:
            study, disk = self._study(Path(tmp).resolve())
            second = study / "config" / "machine.second.local.yaml"
            second.write_text(
                "machine:\n  id: second\nroots:\n  results: results/second\n",
                encoding="utf-8",
            )
            # Named relative to the study, or by an absolute path inside it.
            for named in ("config/machine.second.local.yaml", str(second)):
                with self.subTest(named):
                    completed, invocations = self._run_script(
                        TRIO, study, {"SNP_PIPELINE_DASHBOARD_CONFIG": named}
                    )

                    self.assertEqual(completed.returncode, 0, msg=completed.stderr)
                    runs = self._runs(invocations)
                    self.assertEqual(len(runs), 2)
                    read = disk / "runs" / "second"
                    for args in runs:
                        self.assertEqual(
                            DashboardLaunchersTest._mounts(args),
                            [*self._base(study), f"{read}:{read}:ro"],
                        )
                        self.assertIn(
                            "SNP_PIPELINE_CONFIG=/workspace/config/machine.second.local.yaml",
                            DashboardLaunchersTest._environment(args),
                        )
                    self.assertIn("config/machine.second.local.yaml", completed.stdout)

    def test_a_configuration_the_containers_cannot_see_is_refused(self) -> None:
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            study, _disk = self._study(root)
            outside = root / "machine.yaml"
            outside.write_text("machine:\n  id: outside\n", encoding="utf-8")
            for named in (str(outside), "../machine.yaml"):
                with self.subTest(named):
                    completed, invocations = self._run_script(
                        TRIO, study, {"SNP_PIPELINE_DASHBOARD_CONFIG": named}
                    )

                    self.assertNotEqual(completed.returncode, 0)
                    self.assertEqual(invocations, [])
                    self.assertIn("SNP_PIPELINE_DASHBOARD_CONFIG", completed.stderr)

    def test_a_page_root_outside_the_results_root_is_mounted_too(self) -> None:
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            study, disk = self._study(root)
            baseline = root / "baseline"
            (baseline / "tables").mkdir(parents=True)
            (study / "baseline").symlink_to(baseline)
            completed, invocations = self._run_script(
                TRIO, study, {"GIAB_TRIO_BENCHMARK_ROOT": "baseline"}
            )

            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            for args in self._runs(invocations):
                self.assertEqual(
                    DashboardLaunchersTest._mounts(args),
                    [
                        *self._base(study),
                        f"{baseline}:{baseline}:ro",
                        f"{disk / 'runs'}:{disk / 'runs'}:ro",
                    ],
                )

    def test_a_relative_interpreter_is_found_from_where_the_launcher_ran(self) -> None:
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            study, disk = self._study(root)
            launched_from = root / "elsewhere"
            launched_from.mkdir()
            completed, invocations = self._run_script(
                TRIO,
                study,
                {"SNP_PIPELINE_HOST_PYTHON": os.path.relpath(sys.executable, launched_from)},
                cwd=launched_from,
            )

            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            for args in self._runs(invocations):
                self.assertIn(
                    f"{disk / 'runs'}:{disk / 'runs'}:ro",
                    DashboardLaunchersTest._mounts(args),
                )

    def test_a_refused_mount_stops_the_launcher_before_any_container_is_replaced(
        self,
    ) -> None:
        # podman --volume cannot be handed a path with a colon in it.
        with TemporaryDirectory() as tmp:
            study, disk = self._study(Path(tmp).resolve())
            (study / "results").unlink()
            (disk / "a:b").mkdir()
            (study / "results").symlink_to(disk / "a:b")
            completed, invocations = self._run_script(TRIO, study, {})

            self.assertNotEqual(completed.returncode, 0)
            self.assertEqual(invocations, [])
            self.assertIn("PAGE_MOUNT_REFUSED", completed.stderr)
            self.assertIn("Nothing was started", completed.stderr)

    def test_a_results_root_not_yet_written_is_named_not_fatal(self) -> None:
        with TemporaryDirectory() as tmp:
            study, _disk = self._study(Path(tmp).resolve(), results="results/not_yet")
            completed, invocations = self._run_script(TRIO, study, {})

            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            runs = self._runs(invocations)
            self.assertEqual(len(runs), 2)
            for args in runs:
                self.assertEqual(DashboardLaunchersTest._mounts(args), self._base(study))
            self.assertIn(
                f"not mounted, absent: {study}/results/not_yet", completed.stdout
            )
            self.assertIn("roots.results", completed.stderr)

    def test_a_configuration_without_an_interpreter_to_read_it_is_named(self) -> None:
        with TemporaryDirectory() as tmp:
            study, _disk = self._study(Path(tmp).resolve())
            completed, invocations = self._run_script(
                TRIO, study, {"SNP_PIPELINE_HOST_PYTHON": ""}
            )

            self.assertNotEqual(completed.returncode, 0)
            self.assertEqual(invocations, [])
            self.assertIn(f"{study}/.venv/bin/python", completed.stderr)


if __name__ == "__main__":
    unittest.main()
