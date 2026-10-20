"""The pvc binary the toolkit runs: its subcommands, its identity, its pins."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_var_caller_cli import (
    CONTAINER_PVC_BINARY,
    REQUIRED_SUBCOMMANDS,
    RETIRED_CALL_OPTIONS,
    WALK_ONLY_OPTIONS,
    binary_in_checkout,
    documented_options,
    fit_threads_args,
    measure_binary,
    option_values,
    refuse_flag_values,
    refuse_reserved_options,
    refuse_retired_options,
    refuse_walk_options,
    refuse_walk_options_in_call,
    require_stage_options,
    run_stage_options,
    require_coherent_walk_ground,
    require_current_cli,
    require_pinned_binary,
    require_subcommands,
    require_unchanged_binary,
    run_workflow,
    subcommands,
    validate_binary_pin,
    walks_generic_path_only,
)

# `pvc --help` and `pvc dev --help` of pop_var_caller main at 04077a95, as clap
# prints them (their Commands sections).
PVC_HELP = """Call SNPs, indels and short tandem repeats (STRs) from aligned reads.

Usage: pvc [OPTIONS] <COMMAND>

Commands:
  repeat-catalog        Build the reference's repeat catalogue, once per reference
  call-from-alignments  Call samples from their BAM/CRAM files and write a VCF
  generate-psps         Store each sample's evidence as a psp file
  estimate-parameters   Fit the model's parameters from psp files
  call-from-psps        Call samples from their psp files and write a VCF
  dev                   Tools for developing and debugging the caller
  help                  Print this message or the help of the given subcommand(s)

Options:
      --quiet
          Print only warnings and errors.
"""
DEV_HELP = """Tools for developing and debugging the caller

Usage: pvc dev [OPTIONS] <COMMAND>

Commands:
  inspect-psp             What one psp stored over a BED, as a table
  type-regions            How the reference is divided into repeat and non-repeat ground, as a table
  estimate-contamination  Contamination estimated on its own, for comparing methods
  help                    Print this message or the help of the given subcommand(s)

Options:
      --quiet  Print only warnings and errors.
"""
# `pvc --help` at a87ce7b6, when type-regions and inspect-psp were top-level.
A87CE7B6_HELP = """Top-level CLI for the `pvc` binary

Usage: pvc <COMMAND>

Commands:
  type-regions            Run step 3's walk over a reference
  repeat-catalog          Scan a reference for tandem repeats once
  generate-psps           Walk each sample's alignment files once
  regenerate-census       Rebuild each psp's census
  estimate-parameters     Fit a cohort's parameters from its psps
  call-from-psps          Call a cohort of stored psps
  inspect-psp             Dump what one psp file stored
  help                    Print this message or the help of the given subcommand(s)
"""

# The previous command line, which the toolkit no longer speaks.
OLD_HELP = """Usage: pop_var_caller <COMMAND>

Commands:
  pileup                  Stage 1: run BAQ + pileup over one sample's CRAMs, emit a .psp
  psp-to-pileup           Stream a .psp as samtools-mpileup-style text
  var-calling             Call SNPs across a cohort: `.psp` files → multi-sample VCF
  help                    Print this message or the help of the given subcommand(s)
"""


def _help_of(root: str, dev: str = DEV_HELP, asked: list | None = None):
    """``help_of`` for a binary whose ``--help`` is ``root`` and ``dev --help`` is ``dev``."""

    def help_of(parent: tuple[str, ...]) -> str:
        if asked is not None:
            asked.append(parent)
        if parent == ():
            return root
        if parent == ("dev",):
            return dev
        raise AssertionError(f"asked the help of {parent}")

    return help_of


def test_the_subcommands_are_read_from_the_commands_section() -> None:
    assert subcommands(PVC_HELP) == frozenset(
        {
            "repeat-catalog",
            "call-from-alignments",
            "generate-psps",
            "estimate-parameters",
            "call-from-psps",
            "dev",
            "help",
        }
    )
    assert subcommands(DEV_HELP) == frozenset(
        {"inspect-psp", "type-regions", "estimate-contamination", "help"}
    )


def test_a_help_without_a_commands_section_names_none() -> None:
    assert subcommands("Usage: pvc [OPTIONS]\n\nOptions:\n  -h, --help\n") == frozenset()


def test_each_workflow_names_exactly_the_subcommands_it_runs() -> None:
    """A run fits only when configured to; type-regions is a developer tool, under dev."""
    assert REQUIRED_SUBCOMMANDS == {
        "run": (("generate-psps",), ("call-from-psps",)),
        "run_fit": (("generate-psps",), ("estimate-parameters",), ("call-from-psps",)),
        "type_regions": (("dev", "type-regions"),),
        "catalog_build": (("repeat-catalog",),),
        "catalog_adopt": (("dev", "type-regions"),),
    }
    assert run_workflow(fits=False) == "run"
    assert run_workflow(fits=True) == "run_fit"


@pytest.mark.parametrize("workflow", sorted(REQUIRED_SUBCOMMANDS))
def test_the_current_pvc_has_every_subcommand_each_workflow_runs(workflow: str) -> None:
    top = {path[0] for path in REQUIRED_SUBCOMMANDS[workflow]}
    assert top <= require_current_cli(_help_of(PVC_HELP), workflow=workflow)


def _without(help_text: str, subcommand: str) -> str:
    return "\n".join(
        line for line in help_text.splitlines() if not line.startswith(f"  {subcommand} ")
    )


@pytest.mark.parametrize(
    ("workflow", "path"),
    [(workflow, path) for workflow, paths in sorted(REQUIRED_SUBCOMMANDS.items()) for path in paths],
)
def test_a_help_lacking_a_subcommand_a_workflow_runs_is_refused(
    workflow: str, path: tuple[str, ...]
) -> None:
    root, dev = PVC_HELP, DEV_HELP
    if len(path) == 1:
        root = _without(PVC_HELP, path[0])
    else:
        dev = _without(DEV_HELP, path[1])

    with pytest.raises(InputValidationError) as raised:
        require_current_cli(_help_of(root, dev), workflow=workflow)

    assert raised.value.code == "POP_VAR_CALLER_CLI_OUTDATED"
    assert raised.value.context["missing"] == [" ".join(path)]


def test_a_binary_where_type_regions_was_top_level_is_refused_without_asking_dev() -> None:
    """a87ce7b6 has type-regions but no dev: it is refused for lacking dev type-regions."""
    asked: list = []
    with pytest.raises(InputValidationError) as raised:
        require_current_cli(_help_of(A87CE7B6_HELP, asked=asked), workflow="type_regions")

    assert raised.value.context["missing"] == ["dev type-regions"]
    assert "pvc dev type-regions" in str(raised.value)
    assert asked == [()]


def test_a_parent_s_help_is_asked_once_and_only_when_needed() -> None:
    asked: list = []
    require_current_cli(_help_of(PVC_HELP, asked=asked), workflow="run_fit")
    assert asked == [()]
    asked.clear()
    require_subcommands(
        _help_of(PVC_HELP, asked=asked),
        (("dev", "type-regions"), ("dev", "inspect-psp"), "call-from-psps"),
        workflow="W",
        code="X",
    )
    assert asked == [(), ("dev",)]


def test_a_workflow_does_not_need_what_it_does_not_run() -> None:
    """A run with defaults needs no estimate-parameters; a catalog build only repeat-catalog."""
    require_current_cli(_help_of(_without(PVC_HELP, "estimate-parameters")), workflow="run")
    require_current_cli(_help_of(_without(PVC_HELP, "generate-psps")), workflow="catalog_build")
    require_current_cli(_help_of(_without(PVC_HELP, "repeat-catalog")), workflow="type_regions")


def test_a_binary_of_the_previous_command_line_is_refused_naming_the_build() -> None:
    with pytest.raises(InputValidationError) as raised:
        require_current_cli(_help_of(OLD_HELP), workflow="run_fit")

    assert raised.value.code == "POP_VAR_CALLER_CLI_OUTDATED"
    message = str(raised.value)
    assert "generate-psps" in message and "var-calling" in message
    assert "cargo build --release" in message
    assert raised.value.context["missing"] == [
        " ".join(path) for path in REQUIRED_SUBCOMMANDS["run_fit"]
    ]


def test_a_workflow_names_the_subcommands_it_needs() -> None:
    require_subcommands(_help_of(PVC_HELP), (("dev", "inspect-psp"),), workflow="A trace", code="X")
    with pytest.raises(InputValidationError) as raised:
        require_subcommands(
            _help_of(OLD_HELP), (("dev", "inspect-psp"),), workflow="A trace", code="X_UNSUPPORTED"
        )
    assert raised.value.code == "X_UNSUPPORTED"
    assert "A trace" in str(raised.value)


def _built(tmp_path: Path, content: bytes = b"pvc build\n") -> Path:
    binary = binary_in_checkout(tmp_path / "checkout")
    binary.parent.mkdir(parents=True)
    binary.write_bytes(content)
    return binary


def test_a_binary_is_measured_by_its_sha256_and_version(tmp_path: Path) -> None:
    binary = _built(tmp_path)
    asked: list[list[str]] = []

    def run(command):
        asked.append(list(command))
        return _help_of(PVC_HELP)(tuple(command[1:-1])) if command[-1] == "--help" else "pvc 0.1.0\n"

    measured = measure_binary(host_path=binary, run=run, workflow="run")

    assert measured.sha256 == hashlib.sha256(b"pvc build\n").hexdigest()
    assert measured.version == "pvc 0.1.0"
    assert measured.to_metadata() == {
        "caller_binary": CONTAINER_PVC_BINARY,
        "caller_binary_sha256": measured.sha256,
        "caller_binary_version": "pvc 0.1.0",
    }
    assert asked == [[CONTAINER_PVC_BINARY, "--help"], [CONTAINER_PVC_BINARY, "--version"]]


def test_an_unbuilt_checkout_is_refused_before_anything_is_asked(tmp_path: Path) -> None:
    asked: list[list[str]] = []

    with pytest.raises(InputValidationError) as raised:
        measure_binary(
            host_path=binary_in_checkout(tmp_path),
            run=lambda command: asked.append(list(command)) or "",
            workflow="run",
            checkout=tmp_path,
        )

    assert raised.value.code == "POP_VAR_CALLER_BINARY_MISSING"
    assert "cargo build --release" in str(raised.value)
    assert asked == []


def test_a_pin_is_a_lowercase_sha256() -> None:
    assert validate_binary_pin(None, field="f", code="X") is None
    assert validate_binary_pin("a" * 64, field="f", code="X") == "a" * 64
    for wrong in ("A" * 64, "a" * 63, 7, ""):
        with pytest.raises(InputValidationError) as raised:
            validate_binary_pin(wrong, field="f", code="X_PIN")
        assert raised.value.code == "X_PIN"


def test_a_binary_other_than_the_pinned_one_is_refused() -> None:
    require_pinned_binary("a" * 64, pinned=None, binary="pvc", field="f")
    require_pinned_binary("a" * 64, pinned="a" * 64, binary="pvc", field="f")
    with pytest.raises(InputValidationError) as raised:
        require_pinned_binary("a" * 64, pinned="b" * 64, binary="pvc", field="params.binary_sha256")
    assert raised.value.code == "POP_VAR_CALLER_BINARY_NOT_PINNED"
    assert "params.binary_sha256" in str(raised.value)


def test_a_binary_rebuilt_while_a_run_used_it_is_refused(tmp_path: Path) -> None:
    binary = _built(tmp_path)
    expected = hashlib.sha256(binary.read_bytes()).hexdigest()
    require_unchanged_binary(binary, expected=expected)

    binary.write_bytes(b"another build\n")
    with pytest.raises(CallerExecutionError) as raised:
        require_unchanged_binary(binary, expected=expected)
    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"

    binary.unlink()
    with pytest.raises(CallerExecutionError):
        require_unchanged_binary(binary, expected=expected)


def test_a_binary_that_prints_no_version_is_refused(tmp_path: Path) -> None:
    binary = _built(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        measure_binary(
            host_path=binary,
            run=lambda command: (
                _help_of(PVC_HELP)(tuple(command[1:-1])) if command[-1] == "--help" else "  \n"
            ),
            workflow="run",
        )

    assert raised.value.code == "CALLER_VERSION_EMPTY"


# -- pass-through arguments ------------------------------------------------------


def test_an_option_is_read_in_either_form_and_a_later_one_wins() -> None:
    assert option_values(
        ["--min-copies", "9,6,6,6,5,4", "--x", "--min-purity=0.9", "--min-copies=7,6,6,6,5,4"],
        ("--min-copies", "--min-purity", "--max-period"),
    ) == {"--min-copies": "7,6,6,6,5,4", "--min-purity": "0.9"}
    assert option_values(["--min-period"], ("--min-period",)) == {"--min-period": ""}


def test_the_walk_only_options_are_pvc_s_repeat_criteria_and_ground_settings() -> None:
    """generate-psps --help, "What counts as a repeat" and Advanced, at 04077a95."""
    assert set(WALK_ONLY_OPTIONS) == {
        "--min-copies", "--min-period", "--max-period", "--max-str-len",
        "--max-str-bundle-len", "--min-purity", "--call-satellites", "--generic-path-only",
    }


@pytest.mark.parametrize("option", sorted(WALK_ONLY_OPTIONS))
def test_a_walk_option_among_the_call_s_arguments_is_refused(option: str) -> None:
    for arguments in ([option, "1"], [f"{option}=1"]):
        with pytest.raises(InputValidationError) as raised:
            refuse_walk_options_in_call(
                ["--min-site-quality", "0", *arguments], field="call_args", walk_field="walk_args",
                code="X_WALK_OPTION",
            )
        assert raised.value.code == "X_WALK_OPTION"
        assert raised.value.context["options"] == [option]
        assert raised.value.context["stage"] == "call-from-psps"
        assert "generate-psps option" in str(raised.value) and "walk_args" in str(raised.value)


@pytest.mark.parametrize("option", sorted(WALK_ONLY_OPTIONS))
def test_a_walk_option_among_the_fit_s_arguments_is_refused(option: str) -> None:
    """estimate-parameters reads them from the psps too, and takes none."""
    with pytest.raises(InputValidationError) as raised:
        refuse_walk_options(
            ["--skip-contamination", option], stage="estimate-parameters", field="fit_args",
            walk_field="walk_args", code="X_WALK_OPTION_IN_FIT",
        )
    assert raised.value.code == "X_WALK_OPTION_IN_FIT"
    assert raised.value.context == {
        "field": "fit_args", "stage": "estimate-parameters", "options": [option],
    }
    assert "which estimate-parameters does not take" in str(raised.value)


@pytest.mark.parametrize("argument", ["--generic-path-only=false", "--call-satellites=1"])
def test_a_flag_given_a_value_is_refused(argument: str) -> None:
    refuse_flag_values(["--generic-path-only", "--max-depth=5"], ("--generic-path-only",),
                       field="f", code="X")
    with pytest.raises(InputValidationError) as raised:
        refuse_flag_values(["--max-depth", "5", argument],
                           ("--generic-path-only", "--call-satellites"), field="walk_args",
                           code="X_FLAG")
    assert raised.value.code == "X_FLAG"
    assert raised.value.context["arguments"] == [argument]
    assert "takes with no value" in str(raised.value)


def test_call_arguments_without_walk_options_pass() -> None:
    refuse_walk_options_in_call(
        ["--min-site-quality", "0", "--hidden-dup-fdr", "0", "--max-depth", "500"],
        field="f", walk_field="w", code="X",
    )


@pytest.mark.parametrize(
    ("retired", "replacement"),
    [
        ("--paralog-fdr", "--hidden-dup-fdr"),
        ("--paralog-filter-tag", "--hidden-dup-tag"),
        ("--max-cohort-locus-span", "--max-locus-span"),
        ("--max-read-group-depth", "--max-depth"),
        ("--cohort-locus-builder-regions-len", "--locus-builder-regions-len"),
        ("--max-candidate-alleles", "--max-generic-alleles"),
    ],
)
def test_a_retired_call_option_is_refused_naming_its_replacement(
    retired: str, replacement: str
) -> None:
    assert RETIRED_CALL_OPTIONS[retired] == replacement
    with pytest.raises(InputValidationError) as raised:
        refuse_retired_options(
            [f"{retired}=1"], RETIRED_CALL_OPTIONS, field="call_args", stage="call-from-psps",
            code="X_RETIRED",
        )
    assert raised.value.code == "X_RETIRED"
    assert raised.value.context["options"] == [retired]
    assert f"{retired} -> {replacement}" in str(raised.value)


def test_max_reads_per_position_is_still_a_call_option() -> None:
    """call-from-psps keeps it, as a Developer option following --max-depth."""
    refuse_retired_options(
        ["--max-reads-per-position", "500"], RETIRED_CALL_OPTIONS, field="f", stage="s", code="X"
    )


def test_generic_path_only_is_read_in_either_form() -> None:
    assert walks_generic_path_only(["--generic-path-only"])
    assert not walks_generic_path_only(["--call-satellites", "--max-depth", "500"])
    assert not walks_generic_path_only([])


def test_a_generic_path_only_walk_alone_or_with_other_walk_options_is_coherent() -> None:
    assert require_coherent_walk_ground(
        ["--generic-path-only", "--max-depth", "500"], field="f", code="X"
    )
    assert not require_coherent_walk_ground(
        ["--call-satellites", "--min-copies", "9,6,6,6,5,4"], field="f", code="X"
    )


@pytest.mark.parametrize(
    "other",
    [["--call-satellites"], ["--min-copies", "8,6,6,6,5,4"], ["--max-str-bundle-len=0"],
     ["--min-purity", "0.8"]],
)
def test_generic_path_only_with_what_pvc_refuses_beside_it_is_refused(other: list[str]) -> None:
    with pytest.raises(InputValidationError) as raised:
        require_coherent_walk_ground(
            ["--generic-path-only", *other], field="walk_args", code="X_CONFLICT"
        )
    assert raised.value.code == "X_CONFLICT"
    assert raised.value.context["options"] == [other[0].split("=")[0]]


def test_reserved_options_are_refused_in_either_form() -> None:
    refuse_reserved_options(["--max-depth", "500"], frozenset({"--regions"}),
                            field="f", code="X", why="w")
    for arguments in (["--regions", "r.bed"], ["--regions=r.bed"]):
        with pytest.raises(InputValidationError) as raised:
            refuse_reserved_options(arguments, frozenset({"--regions"}), field="walk_args",
                                    code="X_RESERVED", why="the run config says")
        assert raised.value.code == "X_RESERVED"
        assert raised.value.context["options"] == ["--regions"]


def test_a_fit_is_given_the_run_s_threads_unless_its_arguments_set_fewer() -> None:
    assert fit_threads_args([], threads=6, field="f", code="X") == ["--threads", "6"]
    assert fit_threads_args(["--threads", "2"], threads=6, field="f", code="X") == []
    assert fit_threads_args(["--threads=6"], threads=6, field="f", code="X") == []
    for value in ("7", "0", "two", ""):
        with pytest.raises(InputValidationError) as raised:
            fit_threads_args(["--threads", value], threads=6, field="fit_args", code="X_THREADS")
        assert raised.value.code == "X_THREADS"
        assert raised.value.context["value"] == value
    # A trailing --threads has no value.
    with pytest.raises(InputValidationError) as raised:
        fit_threads_args(["--skip-contamination", "--threads"], threads=6, field="f", code="X")
    assert "(no value)" in str(raised.value)


@pytest.mark.parametrize(
    "arguments", [["--threads", "2", "--threads", "2"], ["--threads=2", "--threads", "3"]]
)
def test_the_fit_s_threads_given_twice_are_refused(arguments: list[str]) -> None:
    with pytest.raises(InputValidationError) as raised:
        fit_threads_args(arguments, threads=6, field="fit_args", code="X_THREADS")
    assert raised.value.code == "X_THREADS"
    assert "set it once" in str(raised.value)


# -- each stage's options, against its --help ---------------------------------------

HELP_DIR = Path(__file__).parent / "fixtures" / "pvc_help"
A87CE7B6_HELP_DIR = Path(__file__).parent / "fixtures" / "pvc_help_a87ce7b6"


def _stage_help(directory: Path):
    def help_of(path: tuple[str, ...]) -> str:
        return (directory / f"{'-'.join(path)}.txt").read_text(encoding="utf-8")

    return help_of


def test_the_option_lines_of_a_help_are_its_options() -> None:
    options = documented_options((HELP_DIR / "estimate-parameters.txt").read_text(encoding="utf-8"))
    assert {"--reference", "--psp", "--output", "--log", "--threads", "--skip-contamination",
            "--help"} <= options
    # The description of --call-satellites names --max-locus-span: not an option.
    assert "--max-locus-span" not in documented_options(
        (HELP_DIR / "generate-psps.txt").read_text(encoding="utf-8")
    )
    assert documented_options("Usage: pvc x\n  some text --not-an-option\n") == frozenset()


@pytest.mark.parametrize("fits", [False, True])
@pytest.mark.parametrize("generic_path_only", [False, True])
def test_every_option_a_run_hands_a_stage_is_in_the_current_help(
    fits: bool, generic_path_only: bool
) -> None:
    stages = run_stage_options(
        walk_args=["--max-depth", "500", *(["--generic-path-only"] if generic_path_only else [])],
        fit_args=["--skip-contamination", "--threads=2"],
        call_args=["--min-site-quality", "0", "--hidden-dup-tag"],
        fits=fits,
        generic_path_only=generic_path_only,
    )
    assert (("estimate-parameters",) in stages) is fits
    assert all(("--catalog" in options) is not generic_path_only for options in stages.values())
    require_stage_options(_stage_help(HELP_DIR), stages, binary="pvc")


def test_a87ce7b6_has_the_subcommands_but_not_the_options_and_is_refused() -> None:
    stages = run_stage_options(
        walk_args=[], fit_args=[], call_args=[], fits=True, generic_path_only=False
    )
    with pytest.raises(InputValidationError) as raised:
        require_stage_options(_stage_help(A87CE7B6_HELP_DIR), stages, binary="pvc-a87ce7b6")

    assert raised.value.code == "POP_VAR_CALLER_STAGE_OPTION_UNKNOWN"
    assert raised.value.context["unknown"] == {
        "estimate-parameters": ["--log", "--threads"],
        "call-from-psps": ["--log"],
    }
    assert "pvc-a87ce7b6 does not document" in str(raised.value)
    assert "pvc estimate-parameters: --log, --threads; pvc call-from-psps: --log" in str(
        raised.value
    )


def test_an_unknown_option_names_its_replacement_or_the_walk() -> None:
    stages = {
        ("generate-psps",): ["--max-reads-per-position"],
        ("estimate-parameters",): ["--str-param-estimates-at-once", "--min-copies"],
        ("call-from-psps",): ["--paralog-fdr", "--no-such-option"],
    }
    with pytest.raises(InputValidationError) as raised:
        require_stage_options(_stage_help(HELP_DIR), stages, binary="pvc")

    notes = raised.value.context["notes"]
    assert "generate-psps --max-reads-per-position -> --max-depth (generate-psps' read cap)" in notes
    assert any(note.startswith("estimate-parameters --str-param-estimates-at-once -> --threads")
               for note in notes)
    assert "estimate-parameters --min-copies: a generate-psps option, recorded in every psp; " \
        "give it to the walk" in notes
    assert "call-from-psps --paralog-fdr -> --hidden-dup-fdr" in notes
    assert raised.value.context["unknown"]["call-from-psps"] == ["--paralog-fdr", "--no-such-option"]


def test_measuring_a_binary_checks_its_stages_when_asked(tmp_path: Path) -> None:
    binary = _built(tmp_path)
    asked: list[tuple[str, ...]] = []

    def run(command):
        if command[-1] == "--version":
            return "pvc 0.1.0\n"
        path = tuple(command[1:-1])
        asked.append(path)
        if path in ((), ("dev",)):
            return _help_of(PVC_HELP)(path)
        return _stage_help(A87CE7B6_HELP_DIR)(path)

    measure_binary(host_path=binary, run=run, workflow="run_fit")
    assert asked == [()]
    with pytest.raises(InputValidationError) as raised:
        measure_binary(
            host_path=binary, run=run, workflow="run_fit",
            stage_options={("estimate-parameters",): ["--log"]},
        )
    assert raised.value.code == "POP_VAR_CALLER_STAGE_OPTION_UNKNOWN"
    assert ("estimate-parameters",) in asked
