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
binaries, whose command line the toolkit no longer speaks. A subcommand is a
path: the developer tools sit under ``pvc dev`` (``pvc dev type-regions``), so
their parent's ``--help`` is asked too. The refusal names what to build.

The arguments a configuration passes through to a stage are checked here too,
before hours of walking: none may restate what the toolkit hands that stage;
none may be an option an earlier command line had (the refusal names its
replacement); the options that decide what a repeat is, and which ground goes
to the SNP/indel model, are the walk's alone (estimate-parameters and
call-from-psps read them from the psps); and ``--generic-path-only`` is refused
with what pvc refuses beside it, which pvc would otherwise say only once the
walk starts.

Those checks know only the options named here. The binary's own ``--help`` of
each stage is the rest: before a run starts, every option the toolkit hands a
stage and every option passed through to it must be one that stage documents
(``require_stage_options``), so an older build that has the subcommands but not
their current options (a87ce7b6: no --log, no fit --threads) is refused before
the walk, not when the fit or the call starts hours later.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.project_config import POP_VAR_CALLER_REPO_CONTAINER_PATH

# Where `cargo build --release` leaves the binary, inside the checkout.
PVC_BINARY_IN_CHECKOUT = PurePosixPath("target/release/pvc")
# The binary as the development container sees it.
CONTAINER_PVC_BINARY = f"{POP_VAR_CALLER_REPO_CONTAINER_PATH}/{PVC_BINARY_IN_CHECKOUT}"
# A subcommand as it is typed after the binary: one word, or more for one under
# a parent (pvc dev type-regions).
SubcommandPath = tuple[str, ...]
WALK_SUBCOMMAND = "generate-psps"
FIT_SUBCOMMAND = "estimate-parameters"
CALL_SUBCOMMAND = "call-from-psps"
CATALOG_SUBCOMMAND = "repeat-catalog"
# pvc's developer tools, under `pvc dev` as of pop_var_caller 04077a95 (they were
# top-level at a87ce7b6).
DEV_SUBCOMMAND = "dev"
TYPE_REGIONS_SUBCOMMAND: SubcommandPath = (DEV_SUBCOMMAND, "type-regions")
INSPECT_PSP_SUBCOMMAND: SubcommandPath = (DEV_SUBCOMMAND, "inspect-psp")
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
REQUIRED_SUBCOMMANDS: dict[str, tuple[SubcommandPath, ...]] = {
    RUN_WORKFLOW: ((WALK_SUBCOMMAND,), (CALL_SUBCOMMAND,)),
    RUN_FIT_WORKFLOW: ((WALK_SUBCOMMAND,), (FIT_SUBCOMMAND,), (CALL_SUBCOMMAND,)),
    TYPE_REGIONS_WORKFLOW: (TYPE_REGIONS_SUBCOMMAND,),
    CATALOG_BUILD_WORKFLOW: ((CATALOG_SUBCOMMAND,),),
    CATALOG_ADOPT_WORKFLOW: (TYPE_REGIONS_SUBCOMMAND,),
}
_WORKFLOW_NAMES = {
    RUN_WORKFLOW: "A pop_var_caller run",
    RUN_FIT_WORKFLOW: "A pop_var_caller run that fits its parameters",
    TYPE_REGIONS_WORKFLOW: "The HipSTR loci build",
    CATALOG_BUILD_WORKFLOW: "The repeat catalog build",
    CATALOG_ADOPT_WORKFLOW: "Adopting a repeat catalog",
}

# The options that decide what a repeat is (generate-psps --help, "What
# counts as a repeat", pop_var_caller 04077a95). They are the walk's alone.
# Every psp records them, and call-from-psps and estimate-parameters read them
# from the psps and take none of them.
REPEAT_CRITERIA_OPTIONS = (
    "--min-copies",
    "--min-period",
    "--max-period",
    "--max-str-len",
    "--max-str-bundle-len",
    "--min-purity",
)
# Which ground the walk hands the SNP/indel model (generate-psps --help,
# Advanced, 04077a95): satellites too, or every repeat -- the latter reading no
# repeat catalog. Every psp records the setting, and the stages after the walk
# follow it. Both are flags: pvc takes no value after either.
CALL_SATELLITES = "--call-satellites"
GENERIC_PATH_ONLY = "--generic-path-only"
GROUND_OPTIONS = (CALL_SATELLITES, GENERIC_PATH_ONLY)
# Everything only the walk decides, which estimate-parameters and
# call-from-psps do not take.
WALK_ONLY_OPTIONS = (*REPEAT_CRITERIA_OPTIONS, *GROUND_OPTIONS)
# Options earlier pvc command lines had, and what replaced each (pvc's
# doc/devel/ng/spec/command_line.md §4.3 and §5.4, pvc's
# src/cli/estimate_parameters.rs refuse_removed_options, and the 04077a95
# --help). They name the replacement when a stage's --help lacks one of them
# (require_stage_options), and are refused by name before the binary is asked:
# pvc would refuse them only when the stage starts, and the call starts after
# the walk, hours in.
RETIRED_WALK_OPTIONS = {
    "--max-reads-per-position": "--max-depth (generate-psps' read cap)",
}
RETIRED_FIT_OPTIONS = {
    "--str-param-estimates-at-once": (
        "--threads (pvc removed the option: the repeat-tract fit holds one class's table "
        "at a time whatever the thread count); the fit is run at the run's threads unless "
        "its arguments set --threads lower"
    ),
}
RETIRED_CALL_OPTIONS = {
    "--paralog-fdr": "--hidden-dup-fdr",
    "--paralog-filter-tag": "--hidden-dup-tag",
    "--max-cohort-locus-span": "--max-locus-span",
    "--max-read-group-depth": "--max-depth",
    "--cohort-locus-builder-regions-len": "--locus-builder-regions-len",
    "--max-candidate-alleles": "--max-generic-alleles",
}
# The fit's threads. estimate-parameters takes --threads as of 04077a95 (a87ce7b6
# had none; 0 would take every core, so it is always passed): the run's own
# unless the fit's arguments set fewer, never more than the run reserved.
FIT_THREADS = "--threads"

# What the toolkit hands each stage itself (run_pop_var_caller.sh run-pipeline
# and the population runner): --catalog unless the walk is given
# --generic-path-only, --regions to the walk only when the run has regions,
# --defaults or --parameters to the call. Each must be an option of its stage's
# --help (require_stage_options).
WALK_PASSED_OPTIONS = (
    "--reference", "--catalog", "--alignment", "--output-dir", "--regions", "--force",
)
FIT_PASSED_OPTIONS = (
    "--reference", "--catalog", "--psp", "--output", "--log", "--force", FIT_THREADS,
)
CALL_PASSED_OPTIONS = (
    "--reference", "--catalog", "--psp", "--output", "--log", "--defaults", "--parameters",
    "--threads",
)
# What a stage's pass-through arguments may not name: what the toolkit hands
# it, and decides, itself. The fit's --threads may be set lower (fit_threads_args).
# The call is not handed --force (an earlier attempt's outputs are removed
# before it), --tmp-dir (its scratch stays beside its VCF, where a killed call's
# is found and removed) nor --regions (call-from-psps has none: the run's
# regions restrict its VCF afterwards).
WALK_RESERVED_OPTIONS = frozenset(WALK_PASSED_OPTIONS)
FIT_RESERVED_OPTIONS = frozenset(FIT_PASSED_OPTIONS) - {FIT_THREADS}
CALL_RESERVED_OPTIONS = frozenset(CALL_PASSED_OPTIONS) | {"--force", "--tmp-dir", "--regions"}
# Where the stages' logs and the call's scratch go, inside the run's
# intermediate/ directory: the walk's beside each psp (pvc's own name,
# <SM>.psp.log), the fit's and the call's under these names (the call's records
# the parameters it scored with); a call's scratch directory is pvc's
# pvc_tmp_<random>, beside its VCF.
WALK_LOG_SUFFIX = ".log"
FIT_LOG_NAME = "pvc_call_parameters.log"
CALL_LOG_NAME = "pvc_calls.log"
CALL_SCRATCH_PREFIX = "pvc_tmp_"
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


# An option line of clap's help: indented two to six spaces, an optional short
# form, then the long one. Descriptions are indented further, so an option a
# description mentions is not read as one.
_OPTION_LINE = re.compile(r"^ {2,6}(?:-[A-Za-z], )?(--[a-z][a-z0-9-]*)")


def documented_options(help_text: str) -> frozenset[str]:
    """The long options a clap subcommand's ``--help`` documents, from its option lines."""
    return frozenset(
        match.group(1) for line in help_text.splitlines() if (match := _OPTION_LINE.match(line))
    )


def subcommand_text(path: SubcommandPath | str) -> str:
    """A subcommand as a person types it after the binary."""
    return path if isinstance(path, str) else " ".join(path)


def _as_path(path: SubcommandPath | str) -> SubcommandPath:
    return (path,) if isinstance(path, str) else tuple(path)


def help_command(binary: str, parent: SubcommandPath = ()) -> list[str]:
    """``<binary> [<parent>...] --help``: what lists ``parent``'s subcommands."""
    return [binary, *parent, "--help"]


def require_subcommands(
    help_of: Callable[[SubcommandPath], str],
    needed: Sequence[SubcommandPath | str],
    *,
    workflow: str,
    code: str,
    binary: str = CONTAINER_PVC_BINARY,
) -> frozenset[str]:
    """Refuse a binary that lacks a subcommand ``workflow`` runs; its top-level ones otherwise.

    ``help_of(parent)`` returns ``<binary> <parent...> --help``: ``()`` for the
    binary's own. A parent is asked only once the level above lists it, so a
    binary without ``dev`` is refused for lacking it, not for what its
    ``dev --help`` printed.
    """
    paths = [_as_path(path) for path in needed]
    listed: dict[SubcommandPath, frozenset[str]] = {(): subcommands(help_of(()))}
    missing: list[str] = []
    for path in paths:
        for depth in range(1, len(path) + 1):
            parent = path[: depth - 1]
            if parent not in listed:
                listed[parent] = subcommands(help_of(parent))
            if path[depth - 1] not in listed[parent]:
                missing.append(subcommand_text(path))
                break
    if not missing:
        return listed[()]
    available = sorted(listed[()])
    raise InputValidationError(
        f"{workflow} runs pvc {', '.join(missing)}, which {binary} does not have (it has: "
        f"{', '.join(available) or 'none'}). It is not the current pop_var_caller "
        f"command line, which the toolkit follows: {BUILD_INSTRUCTION}.",
        code=code,
        context={"binary": binary, "missing": missing, "available": available},
    )


def run_workflow(*, fits: bool) -> str:
    """The workflow a run is: one that fits its parameters needs estimate-parameters."""
    return RUN_FIT_WORKFLOW if fits else RUN_WORKFLOW


def require_current_cli(
    help_of: Callable[[SubcommandPath], str], *, workflow: str, binary: str = CONTAINER_PVC_BINARY
) -> frozenset[str]:
    """Refuse a binary without every subcommand ``workflow`` runs."""
    return require_subcommands(
        help_of,
        REQUIRED_SUBCOMMANDS[workflow],
        workflow=_WORKFLOW_NAMES[workflow],
        code="POP_VAR_CALLER_CLI_OUTDATED",
        binary=binary,
    )


# -- each stage's options, against its --help ---------------------------------------

# What a stage's arguments were in an earlier command line, by stage: the
# replacement a refusal names.
RETIRED_OPTIONS_BY_STAGE: dict[SubcommandPath, Mapping[str, str]] = {
    (WALK_SUBCOMMAND,): RETIRED_WALK_OPTIONS,
    (FIT_SUBCOMMAND,): RETIRED_FIT_OPTIONS,
    (CALL_SUBCOMMAND,): RETIRED_CALL_OPTIONS,
}


def option_names(arguments: Iterable[str]) -> list[str]:
    """The long options ``arguments`` name, in order, each once."""
    names: dict[str, None] = {}
    for argument in arguments:
        if (name := option_name(argument)) is not None:
            names[name] = None
    return list(names)


def run_stage_options(
    *,
    walk_args: Sequence[str],
    fit_args: Sequence[str],
    call_args: Sequence[str],
    fits: bool,
    generic_path_only: bool,
) -> dict[SubcommandPath, list[str]]:
    """Every option a run hands each pvc stage: the toolkit's own and the pass-through ones.

    --catalog is left out under ``--generic-path-only`` (no stage is handed
    one), and the fit only when the run fits.
    """

    def passed(options: Sequence[str]) -> list[str]:
        return [option for option in options if not (generic_path_only and option == "--catalog")]

    stages: dict[SubcommandPath, list[str]] = {
        (WALK_SUBCOMMAND,): [*passed(WALK_PASSED_OPTIONS), *option_names(walk_args)],
    }
    if fits:
        stages[(FIT_SUBCOMMAND,)] = [*passed(FIT_PASSED_OPTIONS), *option_names(fit_args)]
    stages[(CALL_SUBCOMMAND,)] = [*passed(CALL_PASSED_OPTIONS), *option_names(call_args)]
    return {path: list(dict.fromkeys(options)) for path, options in stages.items()}


def require_stage_options(
    help_of: Callable[[SubcommandPath], str],
    stage_options: Mapping[SubcommandPath, Sequence[str]],
    *,
    binary: str = CONTAINER_PVC_BINARY,
) -> None:
    """Refuse a binary whose stages do not document every option they would be handed.

    ``stage_options`` maps each stage to the options it will be given (the
    toolkit's and the pass-through ones, ``run_stage_options``); ``help_of``
    returns ``<binary> <stage...> --help``. An option the stage's help lacks
    would stop that stage when it starts -- the fit and the call after the
    walk, hours in -- so it is refused before anything runs, naming the stage,
    and its replacement when an earlier command line had it, or the walk when
    only the walk takes it.
    """
    unknown: dict[str, list[str]] = {}
    notes: list[str] = []
    for path, options in stage_options.items():
        documented = documented_options(help_of(tuple(path)))
        missing = [option for option in dict.fromkeys(options) if option not in documented]
        if not missing:
            continue
        stage = subcommand_text(path)
        unknown[stage] = missing
        retired = RETIRED_OPTIONS_BY_STAGE.get(tuple(path), {})
        for option in missing:
            if option in retired:
                notes.append(f"{stage} {option} -> {retired[option]}")
            elif option in WALK_ONLY_OPTIONS and tuple(path) != (WALK_SUBCOMMAND,):
                notes.append(
                    f"{stage} {option}: a {WALK_SUBCOMMAND} option, recorded in every psp; "
                    "give it to the walk"
                )
    if not unknown:
        return
    named = "; ".join(f"pvc {stage}: {', '.join(options)}" for stage, options in unknown.items())
    replacements = f" Replacements: {'; '.join(notes)}." if notes else ""
    raise InputValidationError(
        f"{binary} does not document every option its stages would be handed ({named}).{replacements} "
        "Each stage would refuse its unknown option only when it starts, and the fit and the "
        "call start after the walk. Either the binary is not the current pop_var_caller "
        f"command line, which the toolkit follows ({BUILD_INSTRUCTION}), or a configured "
        "argument names an option that stage does not have. Nothing was run.",
        code="POP_VAR_CALLER_STAGE_OPTION_UNKNOWN",
        context={"binary": binary, "unknown": unknown, "notes": notes},
    )


# -- pass-through arguments ------------------------------------------------------


def option_name(argument: str) -> str | None:
    """The long option an argument names (``--x`` or ``--x=value``), else None."""
    if not argument.startswith("--") or argument == "--":
        return None
    return argument.split("=", 1)[0]


def _named(arguments: Sequence[str], options: Iterable[str]) -> list[str]:
    wanted = frozenset(options)
    return sorted({name for argument in arguments if (name := option_name(argument)) in wanted})


def refuse_reserved_options(
    arguments: Sequence[str], reserved: frozenset[str], *, field: str, code: str, why: str
) -> None:
    """Refuse an argument that restates an option the toolkit hands the stage itself."""
    found = _named(arguments, reserved)
    if found:
        raise InputValidationError(
            f"{field} names {', '.join(found)}, which the toolkit passes the stage itself: "
            f"{why}. Set it there.",
            code=code,
            context={"field": field, "options": found},
        )


def refuse_retired_options(
    arguments: Sequence[str],
    retired: Mapping[str, str],
    *,
    field: str,
    stage: str,
    code: str,
) -> None:
    """Refuse an option an earlier pvc command line had, naming what replaced it."""
    found = _named(arguments, retired)
    if found:
        replacements = "; ".join(f"{option} -> {retired[option]}" for option in found)
        raise InputValidationError(
            f"{field} names {', '.join(found)}, which pvc {stage} no longer has: "
            f"{replacements}. Nothing was run.",
            code=code,
            context={"field": field, "options": found, "replacements": {o: retired[o] for o in found}},
        )


def refuse_walk_options(
    arguments: Sequence[str], *, stage: str, field: str, walk_field: str, code: str
) -> None:
    """What a repeat is, and which ground the SNP/indel model calls, are the walk's to say.

    estimate-parameters and call-from-psps read both from the psps' headers and
    take neither option (pop_var_caller 04077a95), so one among their arguments
    would stop that stage, after the walk. Refused before anything runs.
    """
    found = _named(arguments, WALK_ONLY_OPTIONS)
    if found:
        raise InputValidationError(
            f"{field} names {', '.join(found)}, which {stage} does not take: it is a "
            f"{WALK_SUBCOMMAND} option, recorded in every psp, and the stages after the walk "
            f"follow their psps. Give it to the walk ({walk_field}) instead.",
            code=code,
            context={"field": field, "stage": stage, "options": found},
        )


def refuse_walk_options_in_call(
    call_arguments: Sequence[str], *, field: str, walk_field: str, code: str
) -> None:
    """``refuse_walk_options`` for call-from-psps."""
    refuse_walk_options(
        call_arguments, stage=CALL_SUBCOMMAND, field=field, walk_field=walk_field, code=code
    )


def refuse_flag_values(
    arguments: Sequence[str], flags: Iterable[str], *, field: str, code: str
) -> None:
    """Refuse ``--flag=value`` for a flag, which pvc takes with no value.

    ``--generic-path-only=false`` reads as the flag to anything that splits at
    '=', and pvc refuses it: neither reading is what was meant.
    """
    wanted = frozenset(flags)
    found = sorted(
        {argument for argument in arguments if option_name(argument) in wanted and "=" in argument}
    )
    if found:
        raise InputValidationError(
            f"{field} gives {', '.join(found)}: a flag, which pvc takes with no value. "
            "Name the flag alone to set it, or leave it out.",
            code=code,
            context={"field": field, "arguments": found},
        )


def walks_generic_path_only(walk_arguments: Sequence[str]) -> bool:
    """Whether a walk sends every repeat to the SNP/indel model, reading no catalog."""
    return GENERIC_PATH_ONLY in _named(walk_arguments, (GENERIC_PATH_ONLY,))


def require_coherent_walk_ground(walk_arguments: Sequence[str], *, field: str, code: str) -> bool:
    """Refuse what pvc refuses beside ``--generic-path-only``; whether the walk is one.

    A walk with ``--generic-path-only`` reads no repeat catalog and sorts no
    repeats, so pvc refuses it with ``--call-satellites`` (which it already
    implies) and with any setting of what counts as a repeat. ``--catalog`` is
    the toolkit's to pass, and it passes none to such a run's stages.
    """
    if not walks_generic_path_only(walk_arguments):
        return False
    found = _named(walk_arguments, (CALL_SATELLITES, *REPEAT_CRITERIA_OPTIONS))
    if found:
        raise InputValidationError(
            f"{field} names {GENERIC_PATH_ONLY} with {', '.join(found)}, which pvc "
            f"generate-psps refuses together: {GENERIC_PATH_ONLY} sorts no repeats, so no "
            f"setting of what counts as one applies, and it already sends satellites to the "
            f"SNP/indel model ({CALL_SATELLITES}). Keep one.",
            code=code,
            context={"field": field, "options": found},
        )
    return True


def option_values(arguments: Sequence[str], options: Iterable[str]) -> dict[str, str]:
    """The value each of ``options`` is given in ``arguments`` (``--x v`` or ``--x=v``).

    A later occurrence wins; an option given without a value maps to "".
    """
    return {name: values[-1] for name, values in option_occurrences(arguments, options).items()}


def option_occurrences(arguments: Sequence[str], options: Iterable[str]) -> dict[str, list[str]]:
    """Every value each of ``options`` is given, in order; "" for one with no value."""
    wanted = frozenset(options)
    found: dict[str, list[str]] = {}
    index = 0
    while index < len(arguments):
        argument = arguments[index]
        name = option_name(argument)
        if name in wanted:
            if "=" in argument:
                value = argument.split("=", 1)[1]
            else:
                value = arguments[index + 1] if index + 1 < len(arguments) else ""
                index += 1
            found.setdefault(name, []).append(value)
        index += 1
    return found


def fit_threads_args(
    fit_arguments: Sequence[str], *, threads: int, field: str, code: str
) -> list[str]:
    """What a fit is passed beyond its arguments: the run's threads, unless they set fewer.

    estimate-parameters' ``--threads`` defaults to every core, so the fit is
    always handed the run's; its arguments may set it once, from 1 to the run's.
    """
    given = option_occurrences(fit_arguments, (FIT_THREADS,)).get(FIT_THREADS, [])
    if not given:
        return [FIT_THREADS, str(threads)]
    if len(given) > 1:
        raise InputValidationError(
            f"{field} sets {FIT_THREADS} {len(given)} times ({', '.join(v or '(no value)' for v in given)}); "
            "set it once.",
            code=code,
            context={"field": field, "values": given, "threads": threads},
        )
    [value] = given
    if not value.isdigit() or not 1 <= int(value) <= threads:
        raise InputValidationError(
            f"{field} sets {FIT_THREADS} {value or '(no value)'}; it must be a whole number "
            f"from 1 to the run's {threads} threads. 0 would have estimate-parameters take "
            "every core, and more would take cores the run did not reserve.",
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
    stage_options: Mapping[SubcommandPath, Sequence[str]] | None = None,
) -> PvcBinary:
    """Measure pvc: it exists, has the subcommands ``workflow`` runs, and is this file.

    ``run`` executes a command where the stages execute it (the container) and
    returns its stdout; ``host_path`` is the same file as this side reads it.
    With ``stage_options`` (``run_stage_options``), each stage's ``--help``
    must document every option that stage will be handed
    (``require_stage_options``).
    """
    require_binary(Path(host_path), checkout=checkout)

    def help_of(parent: SubcommandPath) -> str:
        return run(help_command(container_path, parent))

    require_current_cli(help_of, workflow=workflow, binary=container_path)
    if stage_options:
        require_stage_options(help_of, stage_options, binary=container_path)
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
