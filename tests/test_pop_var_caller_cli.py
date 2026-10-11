"""The pvc binary the toolkit runs: its subcommands, its identity, its pins."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_var_caller_cli import (
    CONTAINER_PVC_BINARY,
    REQUIRED_SUBCOMMANDS,
    binary_in_checkout,
    fit_concurrency_args,
    measure_binary,
    option_values,
    refuse_reserved_options,
    repeat_criteria,
    require_current_cli,
    require_matching_repeat_criteria,
    require_pinned_binary,
    require_subcommands,
    require_unchanged_binary,
    run_workflow,
    subcommands,
    validate_binary_pin,
)

# `pvc --help` of pop_var_caller main at a87ce7b6, as clap prints it.
PVC_HELP = """Top-level CLI for the `pvc` binary

Usage: pvc <COMMAND>

Commands:
  type-regions            Run step 3's walk over a reference and write the typed-region partition to a file (contig, span, kind, and STR detail per region)
  repeat-catalog          Scan a reference for tandem repeats once and write the catalog beside it, so that every later run reads the file instead of re-scanning the genome (doc/devel/ng/spec/repeat_catalog.md)
  call-from-alignments    Call a cohort of alignment files and write a VCF, in one process
  generate-psps           Walk each sample's alignment files once and store what they showed as a psp, one file per sample, calling nothing
  regenerate-census       Rebuild each psp's census from the records it already holds, without re-reading a single alignment file
  estimate-parameters     Fit a cohort's parameters from its psps and write them as a parameters file
  call-from-psps          Call a cohort of stored psps and write a VCF — psp mode's second stage
  estimate-contamination  Estimate, for each sample in a panel of alignments, what share of its reads came from another individual, and write the answers as JSON
  inspect-psp             Dump what one psp file stored over the regions of a BED, as a TSV with one row per locus and observation
  help                    Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
"""

# The previous command line, which the toolkit no longer speaks.
OLD_HELP = """Usage: pop_var_caller <COMMAND>

Commands:
  pileup                  Stage 1: run BAQ + pileup over one sample's CRAMs, emit a .psp
  psp-to-pileup           Stream a .psp as samtools-mpileup-style text
  var-calling             Call SNPs across a cohort: `.psp` files → multi-sample VCF
  help                    Print this message or the help of the given subcommand(s)
"""


def test_the_subcommands_are_read_from_the_commands_section() -> None:
    assert subcommands(PVC_HELP) == frozenset(
        {
            "type-regions",
            "repeat-catalog",
            "call-from-alignments",
            "generate-psps",
            "regenerate-census",
            "estimate-parameters",
            "call-from-psps",
            "estimate-contamination",
            "inspect-psp",
            "help",
        }
    )


def test_a_help_without_a_commands_section_names_none() -> None:
    assert subcommands("Usage: pvc [OPTIONS]\n\nOptions:\n  -h, --help\n") == frozenset()


def test_each_workflow_names_exactly_the_subcommands_it_runs() -> None:
    """A run fits only when configured to, so only then does it need estimate-parameters."""
    assert REQUIRED_SUBCOMMANDS == {
        "run": ("generate-psps", "call-from-psps"),
        "run_fit": ("generate-psps", "estimate-parameters", "call-from-psps"),
        "type_regions": ("type-regions",),
        "catalog_build": ("repeat-catalog",),
        "catalog_adopt": ("type-regions",),
    }
    assert run_workflow(fits=False) == "run"
    assert run_workflow(fits=True) == "run_fit"


@pytest.mark.parametrize("workflow", sorted(REQUIRED_SUBCOMMANDS))
def test_the_current_pvc_has_every_subcommand_each_workflow_runs(workflow: str) -> None:
    assert set(REQUIRED_SUBCOMMANDS[workflow]) <= require_current_cli(PVC_HELP, workflow=workflow)


def _without(help_text: str, subcommand: str) -> str:
    return "\n".join(
        line for line in help_text.splitlines() if not line.startswith(f"  {subcommand} ")
    )


@pytest.mark.parametrize(
    ("workflow", "subcommand"),
    [(workflow, name) for workflow, names in sorted(REQUIRED_SUBCOMMANDS.items()) for name in names],
)
def test_a_help_lacking_a_subcommand_a_workflow_runs_is_refused(
    workflow: str, subcommand: str
) -> None:
    help_text = _without(PVC_HELP, subcommand)
    assert subcommand not in subcommands(help_text)

    with pytest.raises(InputValidationError) as raised:
        require_current_cli(help_text, workflow=workflow)

    assert raised.value.code == "POP_VAR_CALLER_CLI_OUTDATED"
    assert raised.value.context["missing"] == [subcommand]


def test_a_workflow_does_not_need_what_it_does_not_run() -> None:
    """A run with defaults needs no estimate-parameters; a catalog build only repeat-catalog."""
    require_current_cli(_without(PVC_HELP, "estimate-parameters"), workflow="run")
    require_current_cli(_without(PVC_HELP, "generate-psps"), workflow="catalog_build")
    require_current_cli(_without(PVC_HELP, "repeat-catalog"), workflow="type_regions")


def test_a_binary_of_the_previous_command_line_is_refused_naming_the_build() -> None:
    with pytest.raises(InputValidationError) as raised:
        require_current_cli(OLD_HELP, workflow="run_fit")

    assert raised.value.code == "POP_VAR_CALLER_CLI_OUTDATED"
    message = str(raised.value)
    assert "generate-psps" in message and "var-calling" in message
    assert "cargo build --release" in message
    assert raised.value.context["missing"] == list(REQUIRED_SUBCOMMANDS["run_fit"])


def test_a_workflow_names_the_subcommands_it_needs() -> None:
    require_subcommands(PVC_HELP, ("inspect-psp",), workflow="A trace", code="X")
    with pytest.raises(InputValidationError) as raised:
        require_subcommands(OLD_HELP, ("inspect-psp",), workflow="A trace", code="X_UNSUPPORTED")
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
        return PVC_HELP if command[-1] == "--help" else "pvc 0.1.0\n"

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
            run=lambda command: PVC_HELP if command[-1] == "--help" else "  \n",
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


def test_unset_repeat_criteria_are_pvc_s_defaults_compared_as_numbers() -> None:
    assert repeat_criteria([]) == {
        "--min-copies": (8, 6, 6, 6, 5, 4),
        "--min-period": 1,
        "--max-period": 6,
        "--max-str-len": 100,
        "--min-purity": 0.8,
    }
    # The default stated, or written another way, is the same criterion.
    require_matching_repeat_criteria(
        ["--min-purity", "0.80", "--max-str-len=100"],
        ["--min-copies", "8,6,6,6,5,4"],
        walk_field="walk",
        call_field="call",
        code="X",
    )


@pytest.mark.parametrize(
    ("walk", "call"),
    [
        (["--min-copies", "9,6,6,6,5,4"], []),
        ([], ["--max-str-len=90"]),
        (["--min-period", "2"], ["--min-period", "3"]),
        (["--min-purity", "0.9"], ["--min-purity", "0.85"]),
    ],
)
def test_a_walk_and_a_call_that_disagree_about_a_repeat_are_refused(
    walk: list[str], call: list[str]
) -> None:
    with pytest.raises(InputValidationError) as raised:
        require_matching_repeat_criteria(
            walk, call, walk_field="walk_args", call_field="call_args", code="X_MISMATCH"
        )

    assert raised.value.code == "X_MISMATCH"
    assert "walk_args" in str(raised.value) and "call_args" in str(raised.value)


def test_reserved_options_are_refused_in_either_form() -> None:
    refuse_reserved_options(["--max-reads-per-position", "500"], frozenset({"--regions"}),
                            field="f", code="X", why="w")
    for arguments in (["--regions", "r.bed"], ["--regions=r.bed"]):
        with pytest.raises(InputValidationError) as raised:
            refuse_reserved_options(arguments, frozenset({"--regions"}), field="walk_args",
                                    code="X_RESERVED", why="the run config says")
        assert raised.value.code == "X_RESERVED"
        assert raised.value.context["options"] == ["--regions"]


def test_a_fit_is_given_the_run_s_threads_unless_its_arguments_set_them() -> None:
    assert fit_concurrency_args([], threads=6, field="f", code="X") == [
        "--str-param-estimates-at-once",
        "6",
    ]
    assert fit_concurrency_args(["--str-param-estimates-at-once", "2"], threads=6,
                                field="f", code="X") == []
    assert fit_concurrency_args(["--str-param-estimates-at-once=6"], threads=6,
                                field="f", code="X") == []
    for value in ("7", "0", "two", ""):
        with pytest.raises(InputValidationError) as raised:
            fit_concurrency_args(["--str-param-estimates-at-once", value], threads=6,
                                 field="fit_args", code="X_CONCURRENCY")
        assert raised.value.code == "X_CONCURRENCY"
