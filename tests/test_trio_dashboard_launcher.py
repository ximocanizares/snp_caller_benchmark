"""What `scripts/run_trio_dashboards.sh` mounts, and where it looks for the
notebooks.

The launcher is a shell script, so it is exercised the way anything else runs
it: executed with a stub `podman` first on PATH, which records the arguments it
was handed. The test needs no data -- only the script and two empty temporary
directories -- so it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch


LAUNCHER = Path(__file__).resolve().parents[1] / "scripts" / "run_trio_dashboards.sh"
PROJECT_ROOT = LAUNCHER.parent.parent

STUB_PODMAN = """#!/usr/bin/env bash
{
  for arg in "$@"; do
    printf '%s\\n' "$arg"
  done
  printf 'END-OF-INVOCATION\\n'
} >> "$PODMAN_ARGS_LOG"
"""


class TrioDashboardLauncherTest(unittest.TestCase):
    def _run(self, environment: dict[str, str]) -> list[list[str]]:
        with TemporaryDirectory() as tmp:
            bin_dir = Path(tmp) / "bin"
            bin_dir.mkdir()
            stub = bin_dir / "podman"
            stub.write_text(STUB_PODMAN, encoding="utf-8")
            stub.chmod(0o755)
            log = Path(tmp) / "podman.args"
            log.touch()

            env = dict(os.environ)
            env.pop("SNP_PIPELINE_DASHBOARD_CONFIG", None)
            env.update(environment)
            env["PODMAN_ARGS_LOG"] = str(log)
            env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
            # Keep the launcher off `hostname -I`, which is not portable and is
            # not what this test is about.
            env.setdefault("GIAB_DASHBOARD_HOST", "127.0.0.1")

            completed = subprocess.run(
                [shutil.which("bash") or "bash", str(LAUNCHER)],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                completed.returncode,
                0,
                msg=f"launcher failed: {completed.stderr}",
            )

            invocations: list[list[str]] = []
            current: list[str] = []
            for line in log.read_text(encoding="utf-8").splitlines():
                if line == "END-OF-INVOCATION":
                    invocations.append(current)
                    current = []
                else:
                    current.append(line)
            return invocations

    @staticmethod
    def _dashboard_invocations(invocations: list[list[str]]) -> list[list[str]]:
        return [args for args in invocations if args[:1] == ["run"]]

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

    def test_defaults_to_this_repository_as_the_workspace(self) -> None:
        invocations = self._dashboard_invocations(self._run({}))

        self.assertEqual(len(invocations), 2)
        for args in invocations:
            self.assertEqual(self._mounts(args), [f"{PROJECT_ROOT}:/workspace"])
            self.assertTrue(
                self._notebook(args).startswith("/workspace/marimo/"),
                msg=self._notebook(args),
            )

    def test_workspace_override_mounts_the_study_and_keeps_the_notebooks(self) -> None:
        with TemporaryDirectory() as study:
            study_root = Path(study).resolve()
            invocations = self._dashboard_invocations(
                self._run({"SNP_PIPELINE_WORKSPACE_ROOT": str(study_root)})
            )

            self.assertEqual(len(invocations), 2)
            toolkit_mount = f"/{PROJECT_ROOT.name}"
            for args in invocations:
                self.assertEqual(
                    self._mounts(args),
                    [
                        f"{study_root}:/workspace",
                        f"{PROJECT_ROOT}:{toolkit_mount}",
                    ],
                )
                # The results the dashboards read are relative to the working
                # directory, which stays the study.
                self.assertEqual(args[args.index("-w") + 1], "/workspace")
                # The notebooks are not in the study, so they are named in the
                # repository that does carry them.
                self.assertTrue(
                    self._notebook(args).startswith(f"{toolkit_mount}/marimo/"),
                    msg=self._notebook(args),
                )

    def test_both_dashboards_are_started_on_their_own_ports(self) -> None:
        invocations = self._dashboard_invocations(self._run({}))

        names = [args[args.index("--name") + 1] for args in invocations]
        ports = [args[args.index("--port") + 1] for args in invocations]
        self.assertEqual(names, ["giab-marimo-trio", "giab-marimo-summary"])
        self.assertEqual(ports, ["2718", "2719"])

    @staticmethod
    def _environment(args: list[str]) -> list[str]:
        return sorted(
            args[index + 1]
            for index, value in enumerate(args[: args.index("marimo")])
            if value in ("-e", "--env")
        )

    def test_both_pages_get_the_variables_they_read(self) -> None:
        # The pages read their tables root from GIAB_TRIO_BENCHMARK_ROOT, and
        # the per-sample page its sample from GIAB_SAMPLE_ID and its reference
        # caller from GIAB_REFERENCE_CALLER. A container sees
        # none of the host's environment, so each one that is set is passed
        # on, to both containers, and nothing else is.
        with patch.dict(os.environ):
            for name in ("GIAB_TRIO_BENCHMARK_ROOT", "GIAB_SAMPLE_ID", "GIAB_REFERENCE_CALLER"):
                os.environ.pop(name, None)
            for args in self._dashboard_invocations(self._run({})):
                self.assertEqual(
                    self._environment(args), ["GIAB_DASHBOARD_HOST=127.0.0.1"]
                )

            invocations = self._dashboard_invocations(
                self._run(
                    {
                        "GIAB_TRIO_BENCHMARK_ROOT": "baselines/old caller/trio_benchmark",
                        "GIAB_SAMPLE_ID": "SAMPLE_A",
                        "GIAB_REFERENCE_CALLER": "caller_one",
                        "GIAB_REPEATABILITY_ROOT": "not this page's",
                        "SSR_DASHBOARD_ROOT": "nor this",
                    }
                )
            )
        self.assertEqual(len(invocations), 2)
        for args in invocations:
            self.assertEqual(
                self._environment(args),
                [
                    "GIAB_DASHBOARD_HOST=127.0.0.1",
                    "GIAB_REFERENCE_CALLER=caller_one",
                    "GIAB_SAMPLE_ID=SAMPLE_A",
                    "GIAB_TRIO_BENCHMARK_ROOT=baselines/old caller/trio_benchmark",
                ],
            )


if __name__ == "__main__":
    unittest.main()
