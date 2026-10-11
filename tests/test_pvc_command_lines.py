"""Every pvc command line the toolkit builds speaks the binary's documented options.

``tests/fixtures/pvc_help/`` holds ``pvc --help`` and the ``--help`` of each
subcommand the toolkit runs, captured from the binary the toolkit follows
(``generated_with.json`` says which). The always-run tests take each argv the
toolkit builds -- the managed wrapper's stages (defaults, fit and a parameters
file, with regions and pass-through arguments), a population run's stages
(defaults and fit), the repeat catalog's build and its adoption check, and the
HipSTR loci build's type-regions -- and check every ``--option`` in it against
that subcommand's documented ones. A renamed or retired option fails here, not
hours into a run.

With a real binary (SNP_PIPELINE_TEST_PVC, or pvc on PATH) two more run: the
help files are regenerated and must be byte-identical (else the fixtures are
stale: regenerate them as generated_with.json says), and each argv is run
against paths that do not exist, which pvc must refuse as missing files, never
as a command line it cannot parse (clap's exit 2, "unexpected argument").
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

from conftest import required_tool
from snp_pipeline import hipstr_loci, pop_pop_var_caller, repeat_catalog
from snp_pipeline.population import load_population_config
from snp_pipeline.pop_var_caller_cli import REQUIRED_SUBCOMMANDS, subcommands

import test_pop_pop_var_caller as population_tests
import test_pop_var_caller_wrapper as wrapper_tests

HELP = Path(__file__).parent / "fixtures" / "pvc_help"
HELP_FILES = {
    None: "root.txt",
    "generate-psps": "generate-psps.txt",
    "estimate-parameters": "estimate-parameters.txt",
    "call-from-psps": "call-from-psps.txt",
    "repeat-catalog": "repeat-catalog.txt",
    "type-regions": "type-regions.txt",
}
PVC_ENV = "SNP_PIPELINE_TEST_PVC"
# An option line of clap's help: indented two to six spaces, an optional short
# form, then the long one. Descriptions are indented further.
_OPTION_LINE = re.compile(r"^ {2,6}(?:-[A-Za-z], )?(--[a-z][a-z0-9-]*)")


def documented_options(subcommand: str) -> frozenset[str]:
    text = (HELP / HELP_FILES[subcommand]).read_text(encoding="utf-8")
    return frozenset(match.group(1) for line in text.splitlines() if (match := _OPTION_LINE.match(line)))


def options_in(argv: list[str]) -> set[str]:
    return {argument.split("=", 1)[0] for argument in argv if argument.startswith("--")}


# -- the argvs the toolkit builds ------------------------------------------------------


WRAPPER_MODES = {
    "defaults": ("--defaults",),
    "fit": ("--fit", "--fit-arg", "--skip-contamination", "--fit-arg", "--inbreeding",
            "--fit-arg", "0"),
    "file": ("--parameters", "/w/fit.toml"),
}
PASS_THROUGH = (
    "--walk-arg", "--max-reads-per-position", "--walk-arg", "500",
    "--walk-arg", "--min-copies", "--walk-arg", "8,6,6,6,5,4",
    "--min-copies", "8,6,6,6,5,4",
    "--min-site-quality", "0", "--paralog-fdr", "0",
)


def wrapper_argvs(tmp_path: Path, mode: str) -> list[list[str]]:
    """What run_pop_var_caller.sh run-pipeline hands pvc, from its stand-in's log."""
    required_tool("bgzip")
    required_tool("bcftools")
    outcome, calls = wrapper_tests._run(
        tmp_path,
        *wrapper_tests._pipeline_args(
            tmp_path, *WRAPPER_MODES[mode], "--regions", wrapper_tests._regions(tmp_path),
            *PASS_THROUGH,
        ),
    )
    assert outcome.returncode == 0, outcome.stderr
    return calls


def population_argvs(tmp_path: Path, parameters: str) -> list[list[str]]:
    """Each pvc stage a population run plans, as pvc gets it (after the wrapper)."""
    config = load_population_config(
        population_tests._write_population_config(
            tmp_path,
            caller_fields=(
                f"    parameters: {parameters}\n"
                "    walk_args: [--max-reads-per-position, '500']\n"
                "    call_args: [--min-site-quality, '0']\n"
                + ("    fit_args: [--skip-contamination]\n" if parameters == "fit" else "")
            ),
        ),
        project_root=tmp_path,
    )
    stages = pop_pop_var_caller._build_stages(
        config=config,
        caller_key="pop_var_caller",
        output_dir=tmp_path / "out",
        settings=pop_pop_var_caller._caller_settings(config.raw["callers"]["pop_var_caller"]),
        catalog=tmp_path / "ref.repeats.parquet",
        threads=2,
    )
    return [list(stage.command[1:]) for stage in stages if stage.command[0] != "bcftools"]


def catalog_argvs(tmp_path: Path) -> list[list[str]]:
    fasta = tmp_path / "src" / "ref.fa"
    catalog = tmp_path / "data" / "ref.fa.repeats.parquet"
    return [
        repeat_catalog.build_command(
            fasta=fasta, catalog=catalog, workspace=tmp_path, threads=2, force=True
        ),
        repeat_catalog.verification_command(
            view=tmp_path / "data" / "ref.fa",
            regions=tmp_path / "data" / "verify.bed",
            output=tmp_path / "data" / "typed.tsv",
            workspace=tmp_path,
        ),
    ]


def type_regions_argv(tmp_path: Path) -> list[str]:
    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"
    thresholds = yaml.safe_load(example.read_text(encoding="utf-8"))["loci"]["type_regions"]
    return hipstr_loci.build_type_regions_command(
        binary="pvc",
        reference=tmp_path / "ref.fa",
        regions_bed=tmp_path / "regions.bed",
        output=tmp_path / "typed.tsv",
        thresholds=thresholds,
    )[1:]


def every_argv(tmp_path: Path) -> list[tuple[str, list[str]]]:
    argvs: list[tuple[str, list[str]]] = []
    for mode in WRAPPER_MODES:
        work = tmp_path / f"wrapper_{mode}"
        work.mkdir()
        argvs += [(f"wrapper {mode}", argv) for argv in wrapper_argvs(work, mode)]
    for parameters in ("defaults", "fit"):
        work = tmp_path / f"population_{parameters}"
        work.mkdir()
        argvs += [(f"population {parameters}", argv) for argv in population_argvs(work, parameters)]
    argvs += [("repeat catalog", argv) for argv in catalog_argvs(tmp_path)]
    argvs.append(("hipstr loci", type_regions_argv(tmp_path)))
    return argvs


# -- always run: against the captured help -----------------------------------------------


def test_the_help_fixtures_list_every_subcommand_a_workflow_runs() -> None:
    listed = subcommands((HELP / "root.txt").read_text(encoding="utf-8"))
    needed = {name for names in REQUIRED_SUBCOMMANDS.values() for name in names}
    assert needed <= listed
    assert needed <= set(HELP_FILES)


def test_every_argv_the_toolkit_builds_uses_documented_options(tmp_path: Path) -> None:
    argvs = every_argv(tmp_path)
    seen = {argv[0] for _, argv in argvs}
    # Every subcommand a workflow runs is built somewhere above, so none goes unchecked.
    assert seen == {name for names in REQUIRED_SUBCOMMANDS.values() for name in names}
    for where, argv in argvs:
        undocumented = options_in(argv) - documented_options(argv[0])
        assert not undocumented, f"{where}: pvc {argv[0]} documents no {sorted(undocumented)}"


def test_the_option_reader_reads_option_lines_only() -> None:
    """A description that mentions an option is not an option line."""
    options = documented_options("type-regions")
    assert {"--reference", "--output", "--regions", "--flank-bp", "--help"} <= options
    assert "--catalog" not in options
    assert "--threads" not in documented_options("estimate-parameters")
    assert "--str-param-estimates-at-once" in documented_options("estimate-parameters")


# -- opt in: against the real binary -------------------------------------------------


def real_pvc() -> Path:
    named = os.environ.get(PVC_ENV)
    found = Path(named) if named else (Path(p) if (p := shutil.which("pvc")) else None)
    if found is None or not found.is_file():
        pytest.skip(f"no pvc binary (set {PVC_ENV} to one, or put pvc on PATH)")
    return found


def _help(pvc: Path, subcommand: str | None) -> bytes:
    environment = {key: value for key, value in os.environ.items() if key not in ("COLUMNS", "LINES")}
    return subprocess.run(
        [str(pvc), *([subcommand] if subcommand else []), "--help"],
        check=True,
        capture_output=True,
        env=environment,
    ).stdout


def test_the_help_fixtures_are_what_the_binary_prints() -> None:
    pvc = real_pvc()
    recorded = json.loads((HELP / "generated_with.json").read_text(encoding="utf-8"))
    stale = [
        name for subcommand, name in HELP_FILES.items()
        if _help(pvc, subcommand) != (HELP / name).read_bytes()
    ]
    assert not stale, (
        f"{pvc} prints other help than {stale} (captured from pvc {recorded['pvc_sha256']}): "
        f"regenerate tests/fixtures/pvc_help as generated_with.json says, and check the "
        "toolkit's command lines against the new options"
    )


def test_pvc_parses_every_argv_the_toolkit_builds(tmp_path: Path) -> None:
    pvc = real_pvc()
    absent = tmp_path / "absent"

    def nowhere(argument: str) -> str:
        # Every path names a file that does not exist, so pvc stops at it.
        return f"{absent}{argument}" if argument.startswith("/") else argument

    for where, argv in every_argv(tmp_path):
        outcome = subprocess.run(
            [str(pvc), *(nowhere(argument) for argument in argv)],
            capture_output=True,
            text=True,
            cwd=tmp_path,
            timeout=120,
        )
        assert outcome.returncode != 2 and "unexpected argument" not in outcome.stderr, (
            f"{where}: pvc could not parse {argv}: {outcome.stderr}"
        )
        assert outcome.returncode != 0, f"{where}: pvc ran {argv} over files that do not exist"
