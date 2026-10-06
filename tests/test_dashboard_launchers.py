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


if __name__ == "__main__":
    unittest.main()
