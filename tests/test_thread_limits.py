"""The entry points that multiply matrices cap BLAS and OpenMP to one thread
before numpy loads, and leave a value the user set alone."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from snp_pipeline.thread_limits import SINGLE_THREAD_ENVIRONMENT

ROOT = Path(__file__).resolve().parents[1]

# Records each variable's value at the moment numpy is first imported, then
# imports the entry point given on the command line.
PROBE = """
import importlib, importlib.abc, importlib.util, json, os, sys

seen = {}

class Spy(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name == "numpy" and not seen:
            seen.update({key: os.environ.get(key) for key in json.loads(sys.argv[2])})
        return None

sys.meta_path.insert(0, Spy())
target = sys.argv[1]
if target.endswith(".py"):
    spec = importlib.util.spec_from_file_location("entry_point", target)
    module = importlib.util.module_from_spec(spec)
    sys.modules["entry_point"] = module
    spec.loader.exec_module(module)
else:
    importlib.import_module(target)
print(json.dumps(seen))
"""

ENTRY_POINTS = (
    str(ROOT / "scripts" / "run_coverage_benchmarks.py"),
    "snp_pipeline.benchmark.detail_interval_check",
)


def _environment_at_numpy_import(target: str, environment: dict[str, str]) -> dict:
    import json

    result = subprocess.run(
        [sys.executable, "-c", PROBE, target, json.dumps(sorted(SINGLE_THREAD_ENVIRONMENT))],
        env=environment,
        capture_output=True,
        text=True,
        check=True,
        cwd=ROOT,
    )
    return json.loads(result.stdout.strip().splitlines()[-1])


def _clean_environment() -> dict[str, str]:
    return {
        name: value for name, value in os.environ.items() if name not in SINGLE_THREAD_ENVIRONMENT
    }


@pytest.mark.parametrize("target", ENTRY_POINTS)
def test_an_entry_point_caps_the_thread_pools_before_numpy_loads(target: str) -> None:
    seen = _environment_at_numpy_import(target, _clean_environment())

    assert seen == SINGLE_THREAD_ENVIRONMENT


@pytest.mark.parametrize("target", ENTRY_POINTS)
def test_a_thread_count_the_user_set_is_kept(target: str) -> None:
    environment = {**_clean_environment(), "OPENBLAS_NUM_THREADS": "8"}

    seen = _environment_at_numpy_import(target, environment)

    assert seen["OPENBLAS_NUM_THREADS"] == "8"
    assert seen["OMP_NUM_THREADS"] == "1"


def test_the_limits_module_loads_no_numpy() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys, snp_pipeline.single_threaded; print('numpy' in sys.modules)",
        ],
        capture_output=True,
        text=True,
        check=True,
        cwd=ROOT,
    )

    assert result.stdout.strip() == "False"
