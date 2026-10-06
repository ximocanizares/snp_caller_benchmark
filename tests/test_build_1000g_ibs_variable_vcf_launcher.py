"""Where `scripts/build_1000g_ibs_variable_vcf.sh` reads and writes.

Its outputs default to `data/...`, which used to resolve against the directory
the script sits in: the toolkit's own tree, which holds no data, rather than the
study that runs it. They now resolve against the workspace --
SNP_PIPELINE_WORKSPACE_ROOT, or the working directory -- as the other
launchers' do. Its inputs and its population used to default to one study's
layout (`source/1000_genemes/...`) and population (IBS); they are required now.

The script runs with a stub `bcftools` first on PATH. Nothing here needs
data or bcftools: it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "build_1000g_ibs_variable_vcf.sh"
TOOLKIT = SCRIPT.parent.parent
SOURCE_VCF = Path(
    "source/1000_genemes/snv_vcfs/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.vcf.gz"
)
POPULATION_TABLE = Path(
    "source/1000_genemes/population_data/20130606_g1k_3202_samples_ped_population.txt"
)
OUTPUT_DIRECTORY = Path("data/1000_genomes_snv")

STUB_BCFTOOLS = """#!/usr/bin/env bash
case "$1" in
  query) printf 'HG01\\nHG02\\nHG03\\n' ;;
  view)
    out=""
    previous=""
    for argument in "$@"; do
      [[ "$previous" == --output ]] && out="$argument"
      previous="$argument"
    done
    if [[ -n "$out" ]]; then
      cat > "$out"
    elif [[ " $* " == *" --no-header "* ]]; then
      echo "chr1 100"
    else
      echo "stub vcf stream"
    fi
    ;;
  index) touch "${@: -1}.tbi" ;;
  --version) echo "bcftools stub" ;;
  *) exit 2 ;;
esac
"""

needs_tools = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("bash", "awk", "sort", "wc")),
    reason="the script needs bash, awk, sort and wc",
)


def run_script(
    tmp_path: Path,
    cwd: Path,
    extra_env: dict[str, str] | None = None,
    arguments: list[str] | None = None,
) -> subprocess.CompletedProcess[str]:
    stubs = tmp_path / "stubs"
    stubs.mkdir(exist_ok=True)
    bcftools = stubs / "bcftools"
    bcftools.write_text(STUB_BCFTOOLS, encoding="utf-8")
    bcftools.chmod(0o755)
    environment = {
        key: value
        for key, value in os.environ.items()
        if key not in {"SNP_PIPELINE_WORKSPACE_ROOT", "SOURCE_VCF", "POPULATION_TABLE",
                       "OUT_DIR", "OUTPUT_VCF", "POPULATION", "THREADS"}
    }
    environment["PATH"] = f"{stubs}{os.pathsep}{environment.get('PATH', '')}"
    environment.update(extra_env or {})
    return subprocess.run(
        ["bash", str(SCRIPT), *(arguments or [])],
        cwd=cwd,
        env=environment,
        capture_output=True,
        text=True,
        timeout=60,
    )


def inputs(workspace: Path, population: str = "IBS") -> list[str]:
    return [
        "--source-vcf", str(workspace / SOURCE_VCF),
        "--population-table", str(workspace / POPULATION_TABLE),
        "--population", population,
    ]


def make_workspace(root: Path) -> Path:
    (root / SOURCE_VCF).parent.mkdir(parents=True)
    (root / SOURCE_VCF).write_text("stub source vcf\n")
    (root / POPULATION_TABLE).parent.mkdir(parents=True)
    (root / POPULATION_TABLE).write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "F1 HG01 0 0 1 IBS EUR\n"
        "F2 HG02 0 0 2 IBS EUR\n"
        "F3 HG03 0 0 2 GBR EUR\n"
    )
    return root


@pytest.fixture
def toolkit_output_untouched():
    """The toolkit tree must not gain a data directory from these runs."""
    before = (TOOLKIT / OUTPUT_DIRECTORY).exists()
    yield
    if not before:
        assert not (TOOLKIT / OUTPUT_DIRECTORY).exists()


@needs_tools
def test_it_reads_and_writes_in_the_working_directory(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    workspace = make_workspace(tmp_path / "study")

    result = run_script(tmp_path, cwd=workspace, arguments=inputs(workspace))

    assert result.returncode == 0, result.stderr
    output = workspace / OUTPUT_DIRECTORY
    vcf = output / "IBS.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.variable.vcf.gz"
    assert vcf.read_text() == "stub vcf stream\n"
    assert Path(f"{vcf}.tbi").is_file()
    assert (output / "IBS.samples.txt").read_text() == "HG01\nHG02\n"
    assert str(workspace / SOURCE_VCF) in (output / "README.md").read_text()


@needs_tools
def test_the_workspace_variable_names_the_workspace(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    workspace = make_workspace(tmp_path / "study")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()

    result = run_script(
        tmp_path,
        cwd=elsewhere,
        extra_env={"SNP_PIPELINE_WORKSPACE_ROOT": str(workspace)},
        arguments=inputs(workspace),
    )

    assert result.returncode == 0, result.stderr
    assert (workspace / OUTPUT_DIRECTORY / "IBS.samples.txt").is_file()
    assert list(elsewhere.iterdir()) == []


@needs_tools
def test_an_absent_input_is_named_as_given(tmp_path: Path, toolkit_output_untouched) -> None:
    workspace = tmp_path / "empty_study"
    workspace.mkdir()

    result = run_script(tmp_path, cwd=workspace, arguments=inputs(workspace))

    assert result.returncode == 1
    assert f"Input VCF not found or empty: {workspace / SOURCE_VCF}" in result.stderr
    assert str(TOOLKIT) not in result.stderr


@needs_tools
def test_its_inputs_and_population_have_no_default(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    """They used to be one study's source/1000_genemes/... files and IBS."""
    workspace = make_workspace(tmp_path / "study")

    result = run_script(tmp_path, cwd=workspace)

    assert result.returncode == 2
    for option in ("--source-vcf", "--population-table", "--population"):
        assert f"{option} is required" in result.stderr
    assert "There is no default" in result.stderr
    assert not (workspace / OUTPUT_DIRECTORY).exists()


@needs_tools
def test_the_population_given_is_the_one_kept_and_names_the_outputs(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    workspace = make_workspace(tmp_path / "study")

    result = run_script(tmp_path, cwd=workspace, arguments=inputs(workspace, "GBR"))

    assert result.returncode == 0, result.stderr
    output = workspace / OUTPUT_DIRECTORY
    assert (output / "GBR.samples.population.txt").read_text() == "HG03\n"
    assert (
        output / "GBR.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.variable.vcf.gz"
    ).is_file()


@needs_tools
def test_the_variables_still_stand_in_for_their_options(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    workspace = make_workspace(tmp_path / "study")

    result = run_script(
        tmp_path,
        cwd=workspace,
        extra_env={
            "SOURCE_VCF": str(workspace / SOURCE_VCF),
            "POPULATION_TABLE": str(workspace / POPULATION_TABLE),
            "POPULATION": "IBS",
            "OUT_DIR": str(tmp_path / "elsewhere"),
        },
    )

    assert result.returncode == 0, result.stderr
    assert (tmp_path / "elsewhere" / "IBS.samples.txt").read_text() == "HG01\nHG02\n"


@needs_tools
def test_a_workspace_that_is_not_a_directory_is_refused(
    tmp_path: Path, toolkit_output_untouched
) -> None:
    result = run_script(
        tmp_path, cwd=tmp_path, extra_env={"SNP_PIPELINE_WORKSPACE_ROOT": str(tmp_path / "no")}
    )

    assert result.returncode == 1
    assert "SNP_PIPELINE_WORKSPACE_ROOT is not a directory" in result.stderr
