"""Make a new study from the toolkit's template, beside the toolkit.

A study is its own project: its run configurations, its pinned launchers, its
data and results. It reaches this toolkit as an editable path dependency named
``../snp_caller_benchmark``, and the development container mounts the toolkit
at ``/snp_caller_benchmark`` so that path resolves from /workspace as well. The
layout is therefore part of the contract::

    <parent>/
      snp_caller_benchmark/   this toolkit
      <study>/                the study

This module writes ``templates/study/`` into ``<study>``, with the toolkit's
``config/machine.example.yaml`` as the study's ``config/machine.local.yaml`` to
edit, and says what to do next. It refuses a directory that is not empty, and
a study that would not sit beside this toolkit under that name -- a study
whose first ``uv sync`` fails is not a study.

It runs before the study has an environment, with whatever ``python3`` the
machine has (``scripts/new_study.sh``), so it needs only the standard library.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
from pathlib import Path

from snp_pipeline.errors import InputValidationError, PipelineError

TOOLKIT_DIRECTORY_NAME = "snp_caller_benchmark"
TOOLKIT_DISTRIBUTION = "snp-caller-benchmark"
TEMPLATE_DIRECTORY = Path("templates") / "study"
MACHINE_EXAMPLE = Path("config") / "machine.example.yaml"
MACHINE_LOCAL = Path("config") / "machine.local.yaml"
NAME_PLACEHOLDER = "{{study_name}}"
# What a tool may have left in the template, which is not the template.
_NOT_TEMPLATE = frozenset({"__pycache__", ".ruff_cache", ".pytest_cache", ".mypy_cache"})
# A project name uv accepts (PEP 508): letters, digits, '.', '_' and '-',
# starting and ending with a letter or digit.
_PROJECT_NAME = re.compile(r"^[A-Za-z0-9](?:[A-Za-z0-9._-]*[A-Za-z0-9])?$")


def toolkit_root() -> Path:
    """The checkout this module is imported from: <root>/src/snp_pipeline/."""
    return Path(__file__).resolve().parents[2]


def _normalized(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def _check_name(name: str) -> None:
    if not _PROJECT_NAME.match(name):
        raise InputValidationError(
            f"{name!r} cannot name a study: the directory's name is the project's "
            "name in pyproject.toml, which takes letters, digits, '.', '_' and '-', "
            "and starts and ends with a letter or a digit.",
            code="NEW_STUDY_NAME_INVALID",
            context={"name": name},
        )
    if _normalized(name) == TOOLKIT_DISTRIBUTION:
        raise InputValidationError(
            f"{name!r} cannot name a study: it is the toolkit's own distribution "
            f"name, {TOOLKIT_DISTRIBUTION}, which the study depends on.",
            code="NEW_STUDY_NAME_INVALID",
            context={"name": name},
        )


def _check_target(target: Path) -> None:
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise InputValidationError(
            f"{target} already exists and is not an empty directory. A study is "
            "made in a new or empty directory; nothing was written.",
            code="NEW_STUDY_TARGET_NOT_EMPTY",
            context={"target": str(target)},
        )


def _layout_message(target: Path, toolkit: Path, sibling: Path, found: str) -> str:
    return (
        f"A study must sit beside this toolkit, in a directory named "
        f"{TOOLKIT_DIRECTORY_NAME}: its pyproject.toml and uv.lock name the toolkit "
        f"as ../{TOOLKIT_DIRECTORY_NAME}, and the development container mounts the "
        f"toolkit at /{TOOLKIT_DIRECTORY_NAME} for that path to resolve. "
        f"{sibling} {found}, and this toolkit is {toolkit}. The layout is:\n"
        f"  {target.parent}/\n"
        f"    {TOOLKIT_DIRECTORY_NAME}/   this toolkit (a clone, or a link to one)\n"
        f"    {target.name}/   the new study\n"
        f"Make the study beside the toolkit checkout, or clone the toolkit to "
        f"{sibling}. Nothing was written."
    )


def _check_layout(target: Path, toolkit: Path) -> None:
    sibling = target.parent / TOOLKIT_DIRECTORY_NAME
    if not sibling.exists():
        found = "does not exist"
    elif not os.path.samefile(sibling, toolkit):
        found = "is another directory"
    else:
        return
    raise InputValidationError(
        _layout_message(target, toolkit, sibling, found),
        code="NEW_STUDY_TOOLKIT_NOT_BESIDE",
        context={"target": str(target), "toolkit": str(toolkit), "expected": str(sibling)},
    )


def _render(source: Path, destination: Path, name: str) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    data = source.read_bytes()
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        destination.write_bytes(data)
    else:
        destination.write_text(text.replace(NAME_PLACEHOLDER, name), encoding="utf-8")
    shutil.copymode(source, destination)


def resolve_target(target: Path) -> Path:
    """Where the study will be. Where `../snp_caller_benchmark` leads from it
    is a question for the filesystem, which follows links before taking `..`."""
    return Path(os.path.realpath(Path(target).absolute()))


def instantiate(target: Path, *, toolkit: Path | None = None) -> list[Path]:
    """Write a new study at ``target`` and return the files written.

    Every check runs before anything is written: the name, the directory, the
    toolkit beside it and the template itself.
    """
    toolkit = toolkit or toolkit_root()
    target = resolve_target(target)
    _check_name(target.name)
    _check_target(target)
    _check_layout(target, toolkit)
    template = toolkit / TEMPLATE_DIRECTORY
    example = toolkit / MACHINE_EXAMPLE
    for required in (template, example):
        if not required.exists():
            raise InputValidationError(
                f"The toolkit at {toolkit} has no {required.relative_to(toolkit)}; "
                "it is not a complete checkout. Nothing was written.",
                code="NEW_STUDY_TEMPLATE_MISSING",
                context={"missing": str(required)},
            )

    written: list[Path] = []
    for source in sorted(template.rglob("*")):
        if source.is_dir() or _NOT_TEMPLATE.intersection(source.relative_to(template).parts):
            continue
        destination = target / source.relative_to(template)
        _render(source, destination, target.name)
        written.append(destination)
    machine = target / MACHINE_LOCAL
    machine.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(example, machine)
    written.append(machine)
    return written


def next_steps(target: Path, toolkit: Path) -> str:
    link_note = ""
    if toolkit.name != TOOLKIT_DIRECTORY_NAME:
        link_note = (
            f"\nThe toolkit is reached through {target.parent / TOOLKIT_DIRECTORY_NAME}, "
            f"a link to {toolkit}. Run its scripts through the link, as below: the\n"
            f"container mounts the toolkit under the name of the path it is started by.\n"
        )
    return f"""\
Created study {target.name} at {target}.
{link_note}
Next steps, from {target}:

  1. git init
  2. uv lock && uv sync --extra dev
       The lock binds the study to ../{TOOLKIT_DIRECTORY_NAME}; the first lock
       needs the network (or a uv cache holding every package).
  3. $EDITOR config/machine.local.yaml
       A copy of the toolkit's config/machine.example.yaml: point it at this
       machine's references, datasets and region files, and delete what this
       study does not use. It is gitignored: each machine has its own.
  4. $EDITOR config/intervals.manifest.yaml
       Pin every region file the study measures: its sha256 and extent.
  5. uv run python -m snp_pipeline.project_config --check
  6. git add -A && git commit
       Commit uv.lock: the development container's entrypoint syncs from it.
  7. SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../{TOOLKIT_DIRECTORY_NAME}/scripts/container.sh up

The toolkit's README.md ("Starting a study") explains each step, and its docs/
directory how every workflow runs.
"""


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Make a new study from the toolkit's template. The study's directory "
            f"must be new or empty and sit beside the toolkit checkout, named "
            f"{TOOLKIT_DIRECTORY_NAME}."
        )
    )
    parser.add_argument("directory", type=Path, help="the new study's directory")
    args = parser.parse_args(argv)
    toolkit = toolkit_root()
    try:
        instantiate(args.directory, toolkit=toolkit)
    except PipelineError as exc:
        print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
        return exc.exit_code
    print(next_steps(resolve_target(args.directory), toolkit), end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
