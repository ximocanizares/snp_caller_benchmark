"""This toolkit's own scripts, found where the running toolkit keeps them.

Every caller command runs a wrapper from this toolkit's scripts/:
run_freebayes.sh, run_gatk.sh, run_deepvariant.sh, run_join_per_sample.sh and
run_glnexus.sh. The commands used to name them `./scripts/run_<caller>.sh`,
relative to the working directory -- a study's root -- so every study had to
carry symlinks into the toolkit, and one without them failed every caller run.

They are found here instead, beside the snp_pipeline that is imported. A study
installs this toolkit editable, so that is its checkout: on the host, where the
study's venv finds it; inside the development container, where container.sh
mounts it beside /workspace. Each side resolves its own path, so a command is
built on the side that runs it. A command built on one side to run on the
other names this module and a script, never a path:
``python -m snp_pipeline.toolkit_scripts run_gatk.sh`` prints where the side
that runs it keeps that script, or fails naming what is missing.

What a run records names a script by its place in the toolkit,
``./scripts/<name>``, never by where a machine keeps the toolkit: the reuse
fingerprints, command.sh, and the commands in run metadata and manifests. A
checkout moved, or the same run recorded inside and outside the container, is
not another run. ``./scripts/`` is also how every record written before this
module named the wrappers, so none of those records changed with it. A
population stage's fingerprint measures the script it runs by its content
(``ToolkitScript.content_sha256``), never by size and mtime, which change with
every checkout and can survive an edit.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from functools import cache
from pathlib import Path

from snp_pipeline.errors import InputValidationError, PipelineError

SCRIPTS_DIRECTORY = "scripts"
# How a record names a toolkit script, as every record has named the wrappers.
RECORDED_PREFIX = f"./{SCRIPTS_DIRECTORY}/"


@cache
def toolkit_root() -> Path:
    """The checkout the running snp_pipeline is imported from.

    This file is <root>/src/snp_pipeline/toolkit_scripts.py. Resolved, so a
    checkout reached through a symlink is named by where it is.
    """
    return Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class ToolkitScript:
    """One of the toolkit's scripts: its place in the toolkit, and where it is here.

    ``name`` (``scripts/run_gatk.sh``) is the same on every machine and on both
    sides of the container; ``path`` is where this side finds it, and is only
    for running it.
    """

    name: str
    path: Path

    @property
    def recorded(self) -> str:
        """How a recorded command names it."""
        return f"./{self.name}"

    def content_sha256(self) -> str:
        """What the script does, as a fingerprint measures it.

        Its bytes, not its size and mtime: those change with every checkout,
        copy or machine, and an edit can keep both.
        """
        return hashlib.sha256(self.path.read_bytes()).hexdigest()


def toolkit_script(file_name: str) -> ToolkitScript:
    """The executable ``scripts/<file_name>`` of the running toolkit, or refuse.

    Refused now rather than when it runs: a missing wrapper would otherwise
    surface as exit status 127 or 126 from inside a stage, after the run had
    already been planned and recorded.
    """
    if not file_name or "/" in file_name or file_name in {".", ".."}:
        raise InputValidationError(
            f"{file_name!r} is not a file name in the toolkit's {SCRIPTS_DIRECTORY}/ directory.",
            code="TOOLKIT_SCRIPT_NAME_INVALID",
            context={"script": file_name},
        )
    root = toolkit_root()
    path = root / SCRIPTS_DIRECTORY / file_name
    name = f"{SCRIPTS_DIRECTORY}/{file_name}"
    if not path.is_file() or not os.access(path, os.X_OK):
        state = "is not executable" if path.is_file() else "does not exist"
        raise InputValidationError(
            f"The toolkit's {name} {state}: {path}. Its scripts are found beside the "
            "snp_pipeline that is running, so it has to be imported from a checkout of "
            "snp-caller-benchmark -- installed editable, as a study declares it -- whose "
            f"{SCRIPTS_DIRECTORY}/ is intact, not from a built package.",
            code="TOOLKIT_SCRIPT_MISSING",
            context={"script": name, "path": str(path), "toolkit_root": str(root)},
        )
    return ToolkitScript(name=name, path=path)


def caller_wrapper(caller: str) -> ToolkitScript:
    """The wrapper a caller's commands run: ``scripts/run_<caller>.sh``."""
    return toolkit_script(f"run_{caller}.sh")


def recorded_command(command: Iterable[str]) -> list[str]:
    """``command`` as a record names it: toolkit scripts by their place in the toolkit.

    Every argument that spells this toolkit's scripts directory -- on its own,
    or inside a shell string as FreeBayes' pipeline is -- spells ``./scripts/``
    instead. Nothing else changes, a command that names no toolkit script comes
    back as it was, and a recorded command records as itself.
    """
    prefix = f"{toolkit_root() / SCRIPTS_DIRECTORY}/"
    return [
        part.replace(prefix, RECORDED_PREFIX) if isinstance(part, str) else part
        for part in command
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Print where the running toolkit keeps each named script, one per line, or "
            "fail naming the one it lacks. Run it on the side that will execute them: "
            "inside the development container it answers for the container's toolkit."
        )
    )
    parser.add_argument(
        "scripts",
        nargs="+",
        metavar="SCRIPT",
        help=f"a file name in the toolkit's {SCRIPTS_DIRECTORY}/, e.g. run_gatk.sh",
    )
    args = parser.parse_args(argv)
    try:
        paths = [toolkit_script(name).path for name in args.scripts]
    except PipelineError as exc:
        print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
        return exc.exit_code
    for path in paths:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
