"""Which subcommands the checked-out pop_var_caller has, read from its --help."""

from __future__ import annotations

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_var_caller_cli import require_subcommands, subcommands

# The branch the benchmark runs today, as clap prints it.
CURRENT_HELP = """Top-level CLI for the `pop_var_caller` binary

Usage: pop_var_caller <COMMAND>

Commands:
  pileup                  Stage 1: run BAQ + pileup over one sample's CRAMs, emit a .psp
  psp-to-pileup           Stream a .psp as samtools-mpileup-style text
  estimate-contamination  Estimate per-sample contamination from cohort `.psp` files
  var-calling             Call SNPs across a cohort: `.psp` files → multi-sample VCF
  ssr-catalog             SSR Stage 0: detect tandem repeats in a reference
  ssr-pileup              SSR Stage 1: genotype one sample's BAM/CRAM against an SSR catalog
  ssr-call                SSR Stage 2: merge per-sample `.ssr.psp` evidence across a cohort
  help                    Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
"""


def test_the_subcommands_are_read_from_the_commands_section() -> None:
    assert subcommands(CURRENT_HELP) == frozenset(
        {
            "pileup",
            "psp-to-pileup",
            "estimate-contamination",
            "var-calling",
            "ssr-catalog",
            "ssr-pileup",
            "ssr-call",
            "help",
        }
    )


def test_a_help_without_a_commands_section_names_none() -> None:
    assert subcommands("Usage: pop_var_caller [OPTIONS]\n\nOptions:\n  -h, --help\n") == frozenset()


def test_subcommands_the_binary_has_are_accepted() -> None:
    require_subcommands(
        CURRENT_HELP, ("pileup", "var-calling"), workflow="A run", code="X_UNSUPPORTED"
    )


def test_a_missing_subcommand_is_refused_naming_it_and_what_the_binary_has() -> None:
    with pytest.raises(InputValidationError) as raised:
        require_subcommands(
            CURRENT_HELP,
            ("call-from-psps", "inspect-psp"),
            workflow="The INDEL error trace",
            code="TRACE_CALLER_CLI_UNSUPPORTED",
        )

    assert raised.value.code == "TRACE_CALLER_CLI_UNSUPPORTED"
    message = str(raised.value)
    assert "The INDEL error trace" in message
    assert "call-from-psps, inspect-psp" in message
    assert "var-calling" in message
    assert raised.value.context["missing"] == ["call-from-psps", "inspect-psp"]
