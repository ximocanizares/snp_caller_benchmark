"""Every pvc command line the toolkit builds speaks the binary's documented options.

``tests/fixtures/pvc_help/`` holds ``pvc --help``, ``pvc dev --help`` and the
``--help`` of each subcommand the toolkit runs, captured from the binary the
toolkit follows (``generated_with.json`` says which); a subcommand under a
parent is named by its words joined with ``-`` (``dev-type-regions.txt``). The always-run tests take each argv the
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
from snp_pipeline import pop_var_caller_cli as cli
from snp_pipeline.pop_var_caller_cli import (
    DEV_SUBCOMMAND,
    REQUIRED_SUBCOMMANDS,
    subcommands,
)

import test_pop_pop_var_caller as population_tests
import test_pop_var_caller_wrapper as wrapper_tests

HELP = Path(__file__).parent / "fixtures" / "pvc_help"
HELP_FILES = {
    (): "root.txt",
    ("generate-psps",): "generate-psps.txt",
    ("estimate-parameters",): "estimate-parameters.txt",
    ("call-from-psps",): "call-from-psps.txt",
    ("repeat-catalog",): "repeat-catalog.txt",
    ("dev",): "dev.txt",
    ("dev", "type-regions"): "dev-type-regions.txt",
    # The parked INDEL error trace's (pop_var_caller_indel_trace).
    ("dev", "inspect-psp"): "dev-inspect-psp.txt",
}
PVC_ENV = "SNP_PIPELINE_TEST_PVC"


def documented_options(subcommand: tuple[str, ...]) -> frozenset[str]:
    """The options a captured --help documents, read as the toolkit reads a binary's."""
    return cli.documented_options((HELP / HELP_FILES[subcommand]).read_text(encoding="utf-8"))


def subcommand_of(argv: list[str]) -> tuple[str, ...]:
    """The subcommand an argv runs: its first word, or two under dev."""
    return tuple(argv[:2]) if argv[0] == DEV_SUBCOMMAND else (argv[0],)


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
    "--walk-arg", "--max-depth", "--walk-arg", "500",
    "--walk-arg", "--min-copies", "--walk-arg", "8,6,6,6,5,4",
    "--walk-arg", "--call-satellites",
    "--min-site-quality", "0", "--hidden-dup-fdr", "0", "--max-locus-span", "120",
)
# A walk that reads no catalog, and so no stage of its run is handed one.
GENERIC_PATH_ONLY = ("--walk-arg", "--generic-path-only", "--min-site-quality", "0")


def wrapper_argvs(tmp_path: Path, mode: str, *, generic_path_only: bool = False) -> list[list[str]]:
    """What run_pop_var_caller.sh run-pipeline hands pvc, from its stand-in's log."""
    required_tool("bgzip")
    required_tool("bcftools")
    outcome, calls = wrapper_tests._run(
        tmp_path,
        *wrapper_tests._pipeline_args(
            tmp_path, *WRAPPER_MODES[mode], "--regions", wrapper_tests._regions(tmp_path),
            *(GENERIC_PATH_ONLY if generic_path_only else PASS_THROUGH),
            catalog=not generic_path_only,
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
                "    walk_args: [--max-depth, '500']\n"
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
        work = tmp_path / f"wrapper_{mode}_generic_path_only"
        work.mkdir()
        argvs += [
            (f"wrapper {mode} --generic-path-only", argv)
            for argv in wrapper_argvs(work, mode, generic_path_only=True)
        ]
    for parameters in ("defaults", "fit"):
        work = tmp_path / f"population_{parameters}"
        work.mkdir()
        argvs += [(f"population {parameters}", argv) for argv in population_argvs(work, parameters)]
    argvs += [("repeat catalog", argv) for argv in catalog_argvs(tmp_path)]
    argvs.append(("hipstr loci", type_regions_argv(tmp_path)))
    return argvs


# -- always run: against the captured help -----------------------------------------------


def test_the_help_fixtures_list_every_subcommand_a_workflow_runs() -> None:
    needed = {path for paths in REQUIRED_SUBCOMMANDS.values() for path in paths}
    for path in needed:
        parent = path[:-1]
        listed = subcommands((HELP / HELP_FILES[parent]).read_text(encoding="utf-8"))
        assert path[-1] in listed, path
    assert needed <= set(HELP_FILES)


def test_every_argv_the_toolkit_builds_uses_documented_options(tmp_path: Path) -> None:
    argvs = every_argv(tmp_path)
    seen = {subcommand_of(argv) for _, argv in argvs}
    # Every subcommand a workflow runs is built somewhere above, so none goes unchecked.
    assert seen == {path for paths in REQUIRED_SUBCOMMANDS.values() for path in paths}
    for where, argv in argvs:
        subcommand = subcommand_of(argv)
        undocumented = options_in(argv) - documented_options(subcommand)
        assert not undocumented, f"{where}: pvc {' '.join(subcommand)} documents no {sorted(undocumented)}"


def test_a_generic_path_only_run_hands_no_stage_a_catalog(tmp_path: Path) -> None:
    for mode in WRAPPER_MODES:
        work = tmp_path / mode
        work.mkdir()
        argvs = wrapper_argvs(work, mode, generic_path_only=True)
        assert argvs and all("--catalog" not in argv for argv in argvs), argvs
        assert "--generic-path-only" in argvs[0]


def test_the_option_reader_reads_option_lines_only() -> None:
    """A description that mentions an option is not an option line."""
    options = documented_options(("dev", "type-regions"))
    assert {"--reference", "--output", "--regions", "--flank-bp", "--help"} <= options
    assert "--catalog" not in options
    # 04077a95: the fit takes --threads, and --str-param-estimates-at-once is gone.
    assert "--threads" in documented_options(("estimate-parameters",))
    assert "--str-param-estimates-at-once" not in documented_options(("estimate-parameters",))
    # Its help names --max-locus-span in a description: not an option of the walk.
    assert "--max-locus-span" not in documented_options(("generate-psps",))


# -- the toolkit's lists of pvc's options, against the captured help ---------------------

WALK = ("generate-psps",)
FIT = ("estimate-parameters",)
CALL = ("call-from-psps",)


def test_the_walk_only_options_are_the_walk_s_and_no_later_stage_s() -> None:
    for option in cli.WALK_ONLY_OPTIONS:
        assert option in documented_options(WALK), option
        assert option not in documented_options(FIT), option
        assert option not in documented_options(CALL), option
    # And they are every option of generate-psps' "What counts as a repeat".
    text = (HELP / HELP_FILES[WALK]).read_text(encoding="utf-8")
    criteria = cli.documented_options(text[text.index("What counts as a repeat:"):])
    assert criteria == set(cli.REPEAT_CRITERIA_OPTIONS)


def _first_option(text: str) -> str:
    return re.match(r"--[a-z][a-z0-9-]*", text).group(0)


def test_each_retired_option_is_gone_from_its_stage_and_its_replacement_is_there() -> None:
    for stage, retired in cli.RETIRED_OPTIONS_BY_STAGE.items():
        for option, replacement in retired.items():
            assert option not in documented_options(stage), (stage, option)
            assert _first_option(replacement) in documented_options(stage), (stage, replacement)


def test_what_the_toolkit_hands_each_stage_is_in_its_help() -> None:
    for stage, passed in ((WALK, cli.WALK_PASSED_OPTIONS), (FIT, cli.FIT_PASSED_OPTIONS),
                          (CALL, cli.CALL_PASSED_OPTIONS)):
        assert set(passed) <= documented_options(stage), stage
    # What the call is never handed, and its pass-through may not name: the
    # call has --force and --tmp-dir, and no --regions.
    assert {"--force", "--tmp-dir"} <= documented_options(CALL)
    assert "--regions" not in documented_options(CALL)


def test_the_argvs_the_toolkit_builds_name_only_what_run_stage_options_says(
    tmp_path: Path,
) -> None:
    """The stage-option check asks the binary about what run_stage_options lists;
    the wrapper and the population runner must hand pvc nothing else."""
    passed = {WALK: cli.WALK_PASSED_OPTIONS, FIT: cli.FIT_PASSED_OPTIONS,
              CALL: cli.CALL_PASSED_OPTIONS}
    pass_through = set(cli.option_names([*PASS_THROUGH, *GENERIC_PATH_ONLY]))
    pass_through |= {"--skip-contamination", "--inbreeding", "--min-site-quality", "--max-depth"}
    for where, argv in every_argv(tmp_path):
        stage = subcommand_of(argv)
        if stage in passed:
            assert options_in(argv) - pass_through <= set(passed[stage]), (where, argv)


# -- opt in: against the real binary -------------------------------------------------


def real_pvc() -> Path:
    named = os.environ.get(PVC_ENV)
    found = Path(named) if named else (Path(p) if (p := shutil.which("pvc")) else None)
    if found is None or not found.is_file():
        pytest.skip(f"no pvc binary (set {PVC_ENV} to one, or put pvc on PATH)")
    return found


def _help(pvc: Path, subcommand: tuple[str, ...]) -> bytes:
    environment = {key: value for key, value in os.environ.items() if key not in ("COLUMNS", "LINES")}
    return subprocess.run(
        [str(pvc), *subcommand, "--help"],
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
