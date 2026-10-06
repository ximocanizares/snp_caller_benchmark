"""The documentation's commands are commands that work.

README.md, docs/ and the study template say how every workflow runs, as
commands to copy. A command that names a script that moved, a module that was
renamed, an option a parser no longer takes, or an example configuration the
toolkit does not ship fails for whoever copies it, and nothing else would say
so. So every fenced ``bash`` block is read here:

- a toolkit script it names (``scripts/<name>``, also as ``$TK/<name>``) and a
  notebook (``marimo/<name>.py``) must exist;
- every ``--option`` given to a Python script or to ``python -m
  snp_pipeline.<module>`` must be one its ``--help`` lists;
- every ``config/*.example.*`` file the text names must be one the toolkit
  ships;
- every relative link must lead to a file, and an anchor to a heading in it.

It reads ``--help`` only: nothing here runs a stage.
"""

from __future__ import annotations

import os
import re
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCUMENTS = (
    ROOT / "README.md",
    *sorted((ROOT / "docs").glob("*.md")),
    ROOT / "templates" / "study" / "README.md",
    ROOT / "templates" / "study" / "CLAUDE.md",
)
# Fences inside list items are indented; their content is, by as much.
_FENCE = re.compile(r"^[ \t]*```bash\n(.*?)^[ \t]*```", re.MULTILINE | re.DOTALL)
_PLACEHOLDER = re.compile(r"<[^<>\n]+>")
_SCRIPT = re.compile(r"(?:^|/)scripts/([\w.-]+)$|^\$\{?TK\}?/([\w.-]+)$")
_NOTEBOOK = re.compile(r"(?:^|/)marimo/([\w.-]+\.py)$")
_MODULE = re.compile(r"^snp_pipeline(?:\.\w+)+$")
_OPTION = re.compile(r"^--[a-z0-9][a-z0-9-]*")
_HELP_OPTION = re.compile(r"(?<![\w-])--[a-z0-9][a-z0-9-]*")
_SEPARATORS = frozenset({"|", "||", "&&", ";", ">", ">>", "2>&1", "do", "done", "then", "fi"})
_EXAMPLE = re.compile(r"config/[\w./-]*\.example\.(?:yaml|tsv)")
_LINK = re.compile(r"\]\(([^)\s]+)\)")


def _blocks(path: Path) -> list[str]:
    return _FENCE.findall(path.read_text(encoding="utf-8"))


def _commands(block: str) -> list[list[str]]:
    """Each logical command of a block, as tokens, placeholders neutralized."""
    commands: list[list[str]] = []
    for line in block.replace("\\\n", " ").splitlines():
        line = _PLACEHOLDER.sub("PLACEHOLDER", line)
        try:
            tokens = shlex.split(line, comments=True)
        except ValueError:
            continue
        current: list[str] = []
        for token in tokens:
            if token in _SEPARATORS:
                commands.append(current)
                current = []
            elif token.endswith(";"):
                current.append(token[:-1])
                commands.append(current)
                current = []
            else:
                current.append(token)
        commands.append(current)
    return [command for command in commands if command]


def _target(tokens: list[str], index: int) -> tuple[str, str] | None:
    """What token ``index`` runs: ("script", name), ("module", name) or a notebook."""
    token = tokens[index]
    if "PLACEHOLDER" in token:
        # `scripts/<script>.py` stands for any script, not for one.
        return None
    found = _SCRIPT.search(token)
    if found:
        return "script", found.group(1) or found.group(2)
    found = _NOTEBOOK.search(token)
    if found:
        return "notebook", found.group(1)
    if index > 0 and tokens[index - 1] == "-m" and _MODULE.match(token):
        return "module", token
    return None


def _references() -> list[tuple[str, str, str, tuple[str, ...]]]:
    """(document, kind, name, options) for everything a command runs."""
    found = []
    for path in DOCUMENTS:
        for block in _blocks(path):
            for tokens in _commands(block):
                for index in range(len(tokens)):
                    target = _target(tokens, index)
                    if target is None:
                        continue
                    options = tuple(
                        _OPTION.match(token).group(0)  # type: ignore[union-attr]
                        for token in tokens[index + 1 :]
                        if _OPTION.match(token)
                    )
                    found.append((path.relative_to(ROOT).as_posix(), *target, options))
                    break
    return found


def _help_command(kind: str, name: str) -> list[str] | None:
    if kind == "module":
        return [sys.executable, "-m", name, "--help"]
    if kind == "script" and name.endswith(".py"):
        return [sys.executable, str(ROOT / "scripts" / name), "--help"]
    return None


@cache
def _help(kind: str, name: str) -> str:
    command = _help_command(kind, name)
    assert command is not None
    env = {key: value for key, value in os.environ.items() if key != "PYTHONPATH"}
    env["PYTHONPATH"] = str(ROOT / "src")
    completed = subprocess.run(
        command, cwd=ROOT, env=env, capture_output=True, text=True, check=False, timeout=120
    )
    assert completed.returncode == 0, f"{' '.join(command)} failed:\n{completed.stderr}"
    return completed.stdout


REFERENCES = _references()


def test_the_documents_are_read() -> None:
    """If the reading finds nothing, the checks below prove nothing."""
    kinds = {kind for _, kind, _, _ in REFERENCES}
    assert {"script", "module", "notebook"} <= kinds
    assert len(REFERENCES) > 50


def test_every_script_and_notebook_named_exists() -> None:
    missing = [
        f"{document}: {kind} {name}"
        for document, kind, name, _ in REFERENCES
        if (kind == "script" and not (ROOT / "scripts" / name).is_file())
        or (kind == "notebook" and not (ROOT / "marimo" / name).is_file())
    ]
    assert not missing, "\n".join(missing)


def test_every_module_named_exists() -> None:
    missing = []
    for document, kind, name, _ in REFERENCES:
        if kind != "module":
            continue
        parts = name.split(".")
        base = ROOT / "src" / Path(*parts)
        if not (base.with_suffix(".py").is_file() or (base / "__main__.py").is_file()):
            missing.append(f"{document}: {name}")
    assert not missing, "\n".join(missing)


def test_every_option_given_is_one_the_parser_takes() -> None:
    # A missing script is the test above's to report.
    wanted = sorted(
        {
            (kind, name)
            for _, kind, name, _ in REFERENCES
            if _help_command(kind, name)
            and (kind != "script" or (ROOT / "scripts" / name).is_file())
        }
    )
    with ThreadPoolExecutor(max_workers=8) as pool:
        helps = dict(zip(wanted, pool.map(lambda item: _help(*item), wanted)))
    unknown = []
    for document, kind, name, options in REFERENCES:
        if (kind, name) not in helps:
            continue
        accepted = set(_HELP_OPTION.findall(helps[(kind, name)]))
        unknown.extend(
            f"{document}: {name} {option}" for option in options if option not in accepted
        )
    assert not unknown, "\n".join(unknown)


@pytest.mark.parametrize("path", DOCUMENTS, ids=lambda path: path.relative_to(ROOT).as_posix())
def test_every_example_configuration_named_is_shipped(path: Path) -> None:
    named = set(_EXAMPLE.findall(path.read_text(encoding="utf-8")))
    missing = sorted(name for name in named if not (ROOT / name).is_file())
    assert not missing


def _slug(heading: str) -> str:
    text = heading.strip().lower().replace("`", "")
    text = re.sub(r"[^\w\s-]", "", text)
    return re.sub(r"\s", "-", text)


def _anchors(path: Path) -> set[str]:
    return {
        _slug(line.lstrip("#"))
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith("#")
    }


@pytest.mark.parametrize("path", DOCUMENTS, ids=lambda path: path.relative_to(ROOT).as_posix())
def test_every_relative_link_leads_somewhere(path: Path) -> None:
    broken = []
    text = _FENCE.sub("", path.read_text(encoding="utf-8"))
    for link in _LINK.findall(text):
        if re.match(r"^[a-z]+://", link) or link.startswith("mailto:"):
            continue
        target, _, anchor = link.partition("#")
        destination = (path.parent / target).resolve() if target else path
        if path.is_relative_to(ROOT / "templates"):
            # A study's links lead into the toolkit beside it.
            destination = ROOT / Path(target).relative_to("../snp_caller_benchmark")
        if not destination.exists():
            broken.append(link)
        elif anchor and destination.suffix == ".md" and anchor not in _anchors(destination):
            broken.append(link)
    assert not broken, broken
