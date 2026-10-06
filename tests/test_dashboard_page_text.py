"""What the pages say carries no study: no run name, no figures, no manifest
and no language but English.

The Mendelian page fell back to one study's run id when its table did not
name exactly one, and its prose quoted that study's rates; the contig page
opened one study's manifest first and spoke Spanish; the per-sample trio page
read its false-negative table from `results/...` relative to the working
directory, whatever the results root. Each is checked on the rendered page,
built from tables written here, so the suite needs no study and no data.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from snp_pipeline import project_config
from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeSnpRecord,
    write_false_negative_snps_tsv,
)
from snp_pipeline.benchmark.mendelian import MendelianRecord, write_mendelian_tsv
from snp_pipeline.reporting.dashboard_roots import PAGE_ROOTS

TOOLKIT = Path(__file__).resolve().parents[1]


def _export(
    notebook: str, tmp_path: Path, results: Path, environment: dict[str, str] | None = None
) -> str:
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: text\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {results}\n",
        encoding="utf-8",
    )
    output = tmp_path / f"{Path(notebook).stem}.html"
    env = {
        key: value
        for key, value in os.environ.items()
        if key != "PYTHONPATH"
        and key not in PAGE_ROOTS
        and not key.startswith("CONTIG_DASHBOARD_")
        and key != "GIAB_SAMPLE_ID"
    }
    env.update(
        {
            "PYTHONPATH": str(TOOLKIT / "src"),
            project_config.CONFIG_ENV_VAR: str(machine),
            **(environment or {}),
        }
    )
    subprocess.run(
        [
            sys.executable, "-m", "marimo", "export", "html", "--no-include-code", "--force",
            "--output", str(output), str(TOOLKIT / "marimo" / notebook),
        ],
        cwd=tmp_path,
        env=env,
        check=True,
        capture_output=True,
        timeout=300,
    )
    return output.read_text(encoding="utf-8")


# -- Mendelian -----------------------------------------------------------------------------------


def _mendelian_record(run_id: str, caller: str) -> MendelianRecord:
    return MendelianRecord(
        run_id=run_id,
        caller=caller,
        region_stratum="SOME_STRATUM",
        filter_mode="ALL",
        coverage=30.0,
        replicate=1,
        variant_type="ALL",
        total_sites=10,
        testable_sites=10,
        skipped_missing_gt=0,
        skipped_non_diploid_gt=0,
        mendelian_ok=9,
        mendelian_violation=1,
        apparent_denovo=1,
        hom_alt_missing_parental_transmission=0,
        inherited_allele_combination_invalid=0,
    )


def _mendelian_page(tmp_path: Path, run_ids: tuple[str, ...]) -> str:
    results = tmp_path / "results_root"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    if run_ids:
        write_mendelian_tsv(
            [
                _mendelian_record(run_id, caller)
                for run_id, caller in zip(run_ids, ("freebayes", "gatk", "deepvariant"))
            ],
            tables / "mendelian.tsv",
        )
    return _export("mendelian_dashboard.py", tmp_path, results)


@pytest.mark.parametrize(
    ("run_ids", "shown"),
    [
        ((), "none"),
        (("run_alpha",), "run_alpha"),
        (("run_beta", "run_alpha"), "run_alpha, run_beta"),
    ],
    ids=["no table", "one run", "two runs"],
)
def test_the_mendelian_page_names_the_runs_its_table_names(
    run_ids: tuple[str, ...], shown: str, tmp_path: Path
) -> None:
    page = _unescaped(_mendelian_page(tmp_path, run_ids))
    assert f"Run: <strong>{shown}</strong>" in page
    # No run is assumed when the table does not name exactly one.
    assert "trio_common_100" not in page


def test_the_mendelian_prose_quotes_no_study_figures(tmp_path: Path) -> None:
    page = _unescaped(_mendelian_page(tmp_path, ()))
    # The rates and denominators one study measured, as the page used to quote
    # them: four-decimal rates, a thousands-separated site count, a spread.
    assert re.findall(r"\b0\.0\d{3}\b", page) == []
    assert "1,779" not in page
    assert "1.75x" not in page


def test_the_mendelian_page_lists_a_caller_the_toolkit_does_not_know(tmp_path: Path) -> None:
    """Every caller of mendelian.tsv is the page's, the toolkit's own or not;
    the truth trio is drawn apart from them."""
    results = tmp_path / "results_root"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    write_mendelian_tsv(
        [
            _mendelian_record("run_alpha", "gatk"),
            _mendelian_record("run_alpha", "a_study_caller"),
            _mendelian_record("run_alpha", "truth"),
        ],
        tables / "mendelian.tsv",
    )

    page = _unescaped(_export("mendelian_dashboard.py", tmp_path, results))

    assert "callers in the table: <strong>2</strong>" in page
    # Its tables are looked for, and reported missing, like any other caller's.
    assert "a_study_caller" in page


_ASHKENAZI = re.compile(r"HG00[234]")


def test_the_mendelian_page_names_no_trio_of_its_own(tmp_path: Path) -> None:
    """Its prose and its figures name the trio its tables name, and no other."""
    page = _unescaped(_mendelian_page(tmp_path, ("run_alpha",)))
    assert _ASHKENAZI.findall(page) == []


# -- per-sample trio page --------------------------------------------------------------------------


def _false_negative_table(path: Path) -> None:
    write_false_negative_snps_tsv(
        [
            FalseNegativeSnpRecord(
                run_id="run_alpha",
                caller="gatk",
                sample_id="SAMPLE_A",
                coverage=30.0,
                replicate=1,
                region_stratum="SOME_STRATUM",
                filter_mode="PASS",
                chrom="chr1",
                pos=pos,
                ref="A",
                alt="C",
                truth_qual=50.0,
                truth_snp_total=3,
            )
            for pos in (10, 20, 30)
        ],
        path,
    )


def test_the_trio_page_reads_false_negatives_under_the_configured_results_root(
    tmp_path: Path,
) -> None:
    results = tmp_path / "elsewhere" / "results_root"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    _false_negative_table(tables / "false_negative_snps.tsv")

    page = _unescaped(_export("trio_dashboard.py", tmp_path, results))

    assert "<strong>3 SNPs</strong>" in page
    assert "optional table not generated" not in page


def test_the_trio_page_ignores_a_false_negative_table_beside_the_working_directory(
    tmp_path: Path,
) -> None:
    # Where the page used to look, whatever the configuration said.
    stale = tmp_path / "results" / "trio_benchmark" / "tables"
    stale.mkdir(parents=True)
    _false_negative_table(stale / "false_negative_snps.tsv")
    results = tmp_path / "configured"
    (results / "trio_benchmark" / "tables").mkdir(parents=True)

    page = _unescaped(_export("trio_dashboard.py", tmp_path, results))

    assert "optional table not generated" in page


def test_the_trio_page_offers_no_sample_its_tables_do_not_name(tmp_path: Path) -> None:
    results = tmp_path / "results_root"
    (results / "trio_benchmark" / "tables").mkdir(parents=True)

    page = _unescaped(_export("trio_dashboard.py", tmp_path, results))

    assert _ASHKENAZI.findall(page) == []


def test_the_trio_page_fixed_to_a_sample_offers_that_one(tmp_path: Path) -> None:
    results = tmp_path / "results_root"
    (results / "trio_benchmark" / "tables").mkdir(parents=True)

    page = _unescaped(
        _export("trio_dashboard.py", tmp_path, results, {"GIAB_SAMPLE_ID": "HG005"})
    )

    assert "HG005" in page
    assert _ASHKENAZI.findall(page) == []


# -- repeatability page ------------------------------------------------------------------------------


def test_the_repeatability_page_without_an_experiment_assumes_no_samples(
    tmp_path: Path,
) -> None:
    results = tmp_path / "results_root"
    (results / "repeatability").mkdir(parents=True)

    page = _unescaped(_export("repeatability_dashboard.py", tmp_path, results))

    assert _ASHKENAZI.findall(page) == []


# -- contig compatibility page -----------------------------------------------------------------------

SPANISH = (
    "Compatibilidad",
    "Comprueba",
    "Fuentes inspeccionadas",
    "Contigs evaluables",
    "Muestra",
    "Referencia",
    "Descargar",
    "Coste de la",
    "No se han encontrado",
    "procede de",
    "lecturas",
)


def _contig_page(tmp_path: Path, names: tuple[str, ...], environment: dict[str, str]) -> str:
    manifests = tmp_path / "config" / "manifests"
    manifests.mkdir(parents=True)
    for name in names:
        # Not a valid manifest: the page reports it incompatible, which is
        # enough to see which one it selected.
        (manifests / name).write_text("schema_version: none\n", encoding="utf-8")
    return _unescaped(_export("contig_compatibility_dashboard.py", tmp_path, tmp_path / "r", environment))


def _selected_manifest(page: str) -> str:
    found = re.search(r"data-initial-value='\[\"([^\"]+)\"\]'", page)
    assert found, "no dropdown value in the rendered page"
    return found.group(1)


def test_the_contig_page_speaks_english(tmp_path: Path) -> None:
    page = _contig_page(tmp_path, (), {})
    for phrase in SPANISH:
        assert phrase not in page, phrase
    for heading in ("Contig compatibility", "Inspected sources", "Evaluable contigs", "Cost of the check"):
        assert heading in page, heading
    assert "No manifest was found in" in page


def test_the_contig_page_opens_the_first_manifest_unless_told_otherwise(tmp_path: Path) -> None:
    names = ("manifest.b.yaml", "manifest.a.yaml", "manifest.hg002_100.gatk.yaml")
    page = _contig_page(tmp_path, names, {})
    assert _selected_manifest(page) == "config/manifests/manifest.a.yaml"


def test_the_contig_page_opens_the_manifest_the_variable_names(tmp_path: Path) -> None:
    names = ("manifest.b.yaml", "manifest.a.yaml")
    page = _contig_page(
        tmp_path, names, {"CONTIG_DASHBOARD_MANIFEST": "config/manifests/manifest.b.yaml"}
    )
    assert _selected_manifest(page) == "config/manifests/manifest.b.yaml"


_UNICODE_ESCAPE = re.compile(r"\\+u([0-9a-fA-F]{4})")


def _unescaped(page: str) -> str:
    """The page's text with every layer of escaping undone.

    A cell's HTML sits in marimo's session JSON, inside an attribute, inside
    another JSON string, so `<strong>` arrives as `\\\\u003cstrong\\\\u003e`
    and a quote as `\\\\"`, to a depth that differs by where it sits.
    """
    import html

    text = page
    for _ in range(4):
        text = _UNICODE_ESCAPE.sub(lambda match: chr(int(match.group(1), 16)), text)
        text = html.unescape(text)
        text = re.sub(r'\\+"', '"', text)
    return text
