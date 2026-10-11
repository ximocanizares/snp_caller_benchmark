"""The pop_var_caller binary the toolkit runs, `pvc`, and its command line.

The toolkit follows the caller's current branch, and only that one. Its binary
is ``pvc``, built in the checkout the development container mounts at
/opt/pop_var_caller (``cargo build --release`` leaves it at
``target/release/pvc``). Every workflow runs that file as it is -- nothing
rebuilds it on the way -- so a run names the binary it ran by its sha256, and
the checkout's commit says what it was most likely built from.

Before running anything, a workflow asks the binary's ``--help`` and refuses a
binary without the subcommands that workflow runs (``REQUIRED_SUBCOMMANDS``):
an older build, or the retired ``pop_var_caller`` / ``pop_var_caller_exp``
binaries, whose command line the toolkit no longer speaks. The refusal names
what to build.

The arguments a configuration passes through to a stage are checked here too,
before hours of walking: none may restate what the toolkit hands that stage,
and the options that decide what a repeat is must be the same for the walk and
the call (pvc refuses a mismatch only at the call).
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.project_config import POP_VAR_CALLER_REPO_CONTAINER_PATH

# Where `cargo build --release` leaves the binary, inside the checkout.
PVC_BINARY_IN_CHECKOUT = PurePosixPath("target/release/pvc")
# The binary as the development container sees it.
CONTAINER_PVC_BINARY = f"{POP_VAR_CALLER_REPO_CONTAINER_PATH}/{PVC_BINARY_IN_CHECKOUT}"
WALK_SUBCOMMAND = "generate-psps"
FIT_SUBCOMMAND = "estimate-parameters"
CALL_SUBCOMMAND = "call-from-psps"
TYPE_REGIONS_SUBCOMMAND = "type-regions"
CATALOG_SUBCOMMAND = "repeat-catalog"
# The subcommands each workflow runs. A binary that lacks one is not the
# current command line for it: an older build of the checkout, or a retired
# binary. A run fits (estimate-parameters) only when it is configured to.
RUN_WORKFLOW = "run"
RUN_FIT_WORKFLOW = "run_fit"
TYPE_REGIONS_WORKFLOW = "type_regions"
CATALOG_BUILD_WORKFLOW = "catalog_build"
# Adopting a catalog built elsewhere verifies it with type-regions, which opens
# it against the reference's digests.
CATALOG_ADOPT_WORKFLOW = "catalog_adopt"
REQUIRED_SUBCOMMANDS: dict[str, tuple[str, ...]] = {
    RUN_WORKFLOW: (WALK_SUBCOMMAND, CALL_SUBCOMMAND),
    RUN_FIT_WORKFLOW: (WALK_SUBCOMMAND, FIT_SUBCOMMAND, CALL_SUBCOMMAND),
    TYPE_REGIONS_WORKFLOW: (TYPE_REGIONS_SUBCOMMAND,),
    CATALOG_BUILD_WORKFLOW: (CATALOG_SUBCOMMAND,),
    CATALOG_ADOPT_WORKFLOW: (TYPE_REGIONS_SUBCOMMAND,),
}
_WORKFLOW_NAMES = {
    RUN_WORKFLOW: "A pop_var_caller run",
    RUN_FIT_WORKFLOW: "A pop_var_caller run that fits its parameters",
    TYPE_REGIONS_WORKFLOW: "The HipSTR loci build",
    CATALOG_BUILD_WORKFLOW: "The repeat catalog build",
    CATALOG_ADOPT_WORKFLOW: "Adopting a repeat catalog",
}

# The options that decide what a repeat is, with pvc's defaults (generate-psps
# and call-from-psps --help, pop_var_caller a87ce7b6). Every psp records the
# criteria it was walked with and call-from-psps refuses a cohort called with
# others -- after the walk, which can take hours -- so the toolkit compares
# them before running anything.
REPEAT_CRITERIA_DEFAULTS = {
    "--min-copies": "8,6,6,6,5,4",
    "--min-period": "1",
    "--max-period": "6",
    "--max-str-len": "100",
    "--min-purity": "0.8",
}
# How many repeat-tract strata estimate-parameters fits at once. Its pool is
# exactly this many threads and ignores RAYON_NUM_THREADS; pvc says no value
# changes a fitted number. A fit is passed the run's threads unless its
# arguments say otherwise, and never more than them.
STR_ESTIMATES_AT_ONCE = "--str-param-estimates-at-once"
BUILD_INSTRUCTION = (
    "build it in the checkout, on its current branch: cd <checkout> && cargo build --release "
    "(inside the development container, which has the toolchain)"
)
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")
_READ_BUFFER_BYTES = 16 * 1024 * 1024

# clap lists each subcommand on its own line under "Commands:", indented, with
# its description after two or more spaces.
_COMMANDS_HEADING = "Commands:"
_SUBCOMMAND_LINE = re.compile(r"^\s+([a-z][a-z0-9-]*)(?:\s{2,}|$)")


def subcommands(help_text: str) -> frozenset[str]:
    """The subcommands a clap ``--help`` lists; none if it has no Commands section."""
    names: set[str] = set()
    in_commands = False
    for line in help_text.splitlines():
        if line.strip() == _COMMANDS_HEADING:
            in_commands = True
            continue
        if not in_commands:
            continue
        if not line.strip():
            break
        match = _SUBCOMMAND_LINE.match(line)
        if match:
            names.add(match.group(1))
    return frozenset(names)


def require_subcommands(
    help_text: str,
    needed: Sequence[str],
    *,
    workflow: str,
    code: str,
    binary: str = CONTAINER_PVC_BINARY,
) -> frozenset[str]:
    """Refuse a binary that lacks a subcommand ``workflow`` runs; its subcommands otherwise."""
    available = subcommands(help_text)
    missing = [name for name in needed if name not in available]
    if not missing:
        return available
    raise InputValidationError(
        f"{workflow} runs pvc {', '.join(missing)}, which {binary} does not have (it has: "
        f"{', '.join(sorted(available)) or 'none'}). It is not the current pop_var_caller "
        f"command line, which the toolkit follows: {BUILD_INSTRUCTION}.",
        code=code,
        context={"binary": binary, "missing": missing, "available": sorted(available)},
    )


def run_workflow(*, fits: bool) -> str:
    """The workflow a run is: one that fits its parameters needs estimate-parameters."""
    return RUN_FIT_WORKFLOW if fits else RUN_WORKFLOW


def require_current_cli(
    help_text: str, *, workflow: str, binary: str = CONTAINER_PVC_BINARY
) -> frozenset[str]:
    """Refuse a binary without every subcommand ``workflow`` runs."""
    return require_subcommands(
        help_text,
        REQUIRED_SUBCOMMANDS[workflow],
        workflow=_WORKFLOW_NAMES[workflow],
        code="POP_VAR_CALLER_CLI_OUTDATED",
        binary=binary,
    )


# -- pass-through arguments ------------------------------------------------------


def option_name(argument: str) -> str | None:
    """The long option an argument names (``--x`` or ``--x=value``), else None."""
    if not argument.startswith("--") or argument == "--":
        return None
    return argument.split("=", 1)[0]


def refuse_reserved_options(
    arguments: Sequence[str], reserved: frozenset[str], *, field: str, code: str, why: str
) -> None:
    """Refuse an argument that restates an option the toolkit hands the stage itself."""
    found = sorted(
        {name for argument in arguments if (name := option_name(argument)) in reserved}
    )
    if found:
        raise InputValidationError(
            f"{field} names {', '.join(found)}, which the toolkit passes the stage itself: "
            f"{why}. Set it there.",
            code=code,
            context={"field": field, "options": found},
        )


def option_values(arguments: Sequence[str], options: Iterable[str]) -> dict[str, str]:
    """The value each of ``options`` is given in ``arguments`` (``--x v`` or ``--x=v``).

    A later occurrence wins; an option given without a value maps to "".
    """
    wanted = frozenset(options)
    found: dict[str, str] = {}
    index = 0
    while index < len(arguments):
        argument = arguments[index]
        name = option_name(argument)
        if name in wanted:
            if "=" in argument:
                found[name] = argument.split("=", 1)[1]
            else:
                found[name] = arguments[index + 1] if index + 1 < len(arguments) else ""
                index += 1
        index += 1
    return found


def _criterion(option: str, value: str) -> object:
    """A criterion's value as pvc compares it: numbers as numbers."""
    try:
        if option == "--min-copies":
            return tuple(int(part) for part in value.split(","))
        if option == "--min-purity":
            return float(value)
        return int(value)
    except ValueError:
        return value


def repeat_criteria(arguments: Sequence[str]) -> dict[str, object]:
    """What a stage's arguments make a repeat: every criterion, pvc's default where unset."""
    given = option_values(arguments, REPEAT_CRITERIA_DEFAULTS)
    return {
        option: _criterion(option, given.get(option, default))
        for option, default in REPEAT_CRITERIA_DEFAULTS.items()
    }


def require_matching_repeat_criteria(
    walk_arguments: Sequence[str],
    call_arguments: Sequence[str],
    *,
    walk_field: str,
    call_field: str,
    code: str,
) -> None:
    """The walk and the call must cut the genome into repeats alike, or pvc refuses the call.

    Refused here, before the walk: pvc refuses it only at the call, hours later.
    """
    walk = repeat_criteria(walk_arguments)
    call = repeat_criteria(call_arguments)
    differ = {
        option: {"walk": walk[option], "call": call[option]}
        for option in REPEAT_CRITERIA_DEFAULTS
        if walk[option] != call[option]
    }
    if differ:
        detail = "; ".join(
            f"{option} walk {values['walk']} and call {values['call']}"
            for option, values in differ.items()
        )
        raise InputValidationError(
            f"{walk_field} and {call_field} disagree about what a repeat is ({detail}; pvc's "
            "defaults fill what is unset). Every psp records the criteria it was walked "
            "with and call-from-psps refuses a cohort called with others, after the walk. "
            f"Give {', '.join(differ)} the same value in both.",
            code=code,
            context={"differ": {k: {s: str(v) for s, v in d.items()} for k, d in differ.items()}},
        )


def fit_concurrency_args(
    fit_arguments: Sequence[str], *, threads: int, field: str, code: str
) -> list[str]:
    """What a fit is passed beyond its arguments: strata fitted at once, the run's threads.

    estimate-parameters fits ``--str-param-estimates-at-once`` strata at once on a
    pool of exactly that many threads (RAYON_NUM_THREADS does not size it), so a
    fit's arguments may set it, never above the run's threads.
    """
    given = option_values(fit_arguments, (STR_ESTIMATES_AT_ONCE,))
    if STR_ESTIMATES_AT_ONCE not in given:
        return [STR_ESTIMATES_AT_ONCE, str(threads)]
    value = given[STR_ESTIMATES_AT_ONCE]
    if not value.isdigit() or not 1 <= int(value) <= threads:
        raise InputValidationError(
            f"{field} sets {STR_ESTIMATES_AT_ONCE} {value or '(no value)'}; it must be a whole "
            f"number from 1 to the run's {threads} threads. estimate-parameters runs that many "
            "threads whatever RAYON_NUM_THREADS says, so more would take cores the run did "
            "not reserve.",
            code=code,
            context={"field": field, "value": value, "threads": threads},
        )
    return []


def binary_in_checkout(checkout: Path | str) -> Path:
    """Where ``cargo build --release`` leaves pvc in ``checkout``."""
    return Path(checkout) / PVC_BINARY_IN_CHECKOUT


def require_binary(binary: Path, *, checkout: Path | str | None = None) -> Path:
    """Refuse a checkout whose pvc has not been built."""
    if Path(binary).is_file():
        return Path(binary)
    where = f" in {checkout}" if checkout is not None else ""
    raise InputValidationError(
        f"There is no pvc binary at {binary}: pop_var_caller has not been built{where}. "
        f"The toolkit runs the binary as it is and builds nothing; {BUILD_INSTRUCTION}.",
        code="POP_VAR_CALLER_BINARY_MISSING",
        context={"binary": str(binary), "checkout": None if checkout is None else str(checkout)},
    )


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb", buffering=_READ_BUFFER_BYTES) as handle:
        while chunk := handle.read(_READ_BUFFER_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def validate_binary_pin(value: object, *, field: str, code: str) -> str | None:
    """An optional pin: None, or the 64-hex lowercase sha256 of a pvc binary."""
    if value is None:
        return None
    if not isinstance(value, str) or SHA256_PATTERN.fullmatch(value) is None:
        raise InputValidationError(
            f"{field} must be the 64-hex lowercase sha256 of the pvc binary "
            f"(`sha256sum {CONTAINER_PVC_BINARY}`), not {value!r}.",
            code=code,
            context={"field": field, "value": value},
        )
    return value


def require_pinned_binary(found: str, *, pinned: str | None, binary: str, field: str) -> None:
    """The binary that will run must be the one a configuration pins, if it pins one."""
    if pinned is None or found == pinned:
        return
    raise InputValidationError(
        f"{binary} has sha256 {found}; {field} pins {pinned}. It is another build of pvc, "
        "whose calls may differ. Pin this one if it is meant (a new pin is a new "
        "experiment), or restore the pinned build. Nothing was run.",
        code="POP_VAR_CALLER_BINARY_NOT_PINNED",
        context={"binary": binary, "sha256": found, "pinned": pinned, "field": field},
    )


def require_unchanged_binary(host_binary: Path, *, expected: str) -> None:
    """The binary must still be the one measured when the run started.

    A rebuild of the checkout during a run replaces target/release/pvc, and the
    stages started after it would run another caller than the one recorded.
    """
    found = sha256_of(host_binary) if Path(host_binary).is_file() else "<missing>"
    if found == expected:
        return
    raise CallerExecutionError(
        f"{host_binary} changed while the run used it (sha256 {found}, {expected} when the "
        "run started): the checkout was rebuilt. The run's stages may have run different "
        "builds, so it names no one caller. Leave the binary alone while a run uses it, "
        "and run again.",
        code="POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN",
        context={"binary": str(host_binary), "sha256": found, "expected": expected},
    )


@dataclass(frozen=True)
class PvcBinary:
    """The pvc binary a run executes, measured before it runs anything."""

    # As the stages name it: the container's path.
    path: str
    # The same file as this side reads it, for its sha256.
    host_path: str
    sha256: str
    version: str

    def to_metadata(self) -> dict[str, str]:
        return {
            "caller_binary": self.path,
            "caller_binary_sha256": self.sha256,
            "caller_binary_version": self.version,
        }


def measure_binary(
    *,
    host_path: Path,
    run: Callable[[Sequence[str]], str],
    workflow: str,
    container_path: str = CONTAINER_PVC_BINARY,
    checkout: Path | str | None = None,
) -> PvcBinary:
    """Measure pvc: it exists, has the subcommands ``workflow`` runs, and is this file.

    ``run`` executes a command where the stages execute it (the container) and
    returns its stdout; ``host_path`` is the same file as this side reads it.
    """
    require_binary(Path(host_path), checkout=checkout)
    require_current_cli(run([container_path, "--help"]), workflow=workflow, binary=container_path)
    version = run([container_path, "--version"]).strip()
    if not version:
        raise InputValidationError(
            f"{container_path} --version printed nothing.",
            code="CALLER_VERSION_EMPTY",
            context={"caller": "pop_var_caller", "binary": container_path},
        )
    return PvcBinary(
        path=container_path,
        host_path=str(host_path),
        sha256=sha256_of(Path(host_path)),
        version=version.splitlines()[0],
    )
