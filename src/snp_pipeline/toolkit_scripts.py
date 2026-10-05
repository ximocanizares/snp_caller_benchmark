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
import re
import sys
from collections.abc import Callable, Iterable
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

    A script is rewritten to ``./scripts/<name>`` where it stands alone: as a
    whole argument, or as a whole token of a shell string such as FreeBayes'
    pipeline, bare or quoted the way the shell quotes it. The toolkit's path
    anywhere else -- inside another path, after an option's ``=``, naming a
    file that is not one of its scripts -- is data and stays as it is. A command
    that names no toolkit script comes back as it was, and a recorded command
    records as itself.
    """
    scripts = toolkit_root() / SCRIPTS_DIRECTORY
    return [
        _recorded_argument(part, scripts) if isinstance(part, str) else part
        for part in command
    ]


def _recorded_argument(argument: str, scripts: Path) -> str:
    name = _script_name(argument, scripts)
    if name is not None:
        return f"{RECORDED_PREFIX}{name}"
    for pattern, render in _token_patterns(scripts):
        argument = pattern.sub(
            lambda match: (
                render(match.group("name"))
                if _script_name(f"{scripts}/{match.group('name')}", scripts) is not None
                else match.group(0)
            ),
            argument,
        )
    return argument


@cache
def _token_patterns(scripts: Path) -> tuple[tuple[re.Pattern[str], Callable[[str], str]], ...]:
    """A script's path as one whole token of a shell string: bare, or quoted."""
    name = r"(?P<name>[^/\s']+)"
    whole = (r"(?<!\S)", r"(?!\S)")
    # The opening quote and the directory, as _shell_quoted spells them.
    quoted_directory = _shell_quoted(f"{scripts}/")[:-1]
    return (
        (
            re.compile(whole[0] + re.escape(quoted_directory) + name + "'" + whole[1]),
            lambda script: f"'{RECORDED_PREFIX}{script}'",
        ),
        (
            re.compile(whole[0] + re.escape(f"{scripts}/") + name + whole[1]),
            lambda script: f"{RECORDED_PREFIX}{script}",
        ),
    )


def _shell_quoted(value: str) -> str:
    """``value`` single-quoted, as the population runners quote a pipeline's words."""
    return "'" + value.replace("'", "'\"'\"'") + "'"


def _script_name(argument: str, scripts: Path) -> str | None:
    """The file name, when ``argument`` is exactly the path of one of the scripts."""
    prefix = f"{scripts}/"
    if not argument.startswith(prefix):
        return None
    name = argument[len(prefix) :]
    path = scripts / name
    if not name or "/" in name or not path.is_file() or not os.access(path, os.X_OK):
        return None
    return name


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
