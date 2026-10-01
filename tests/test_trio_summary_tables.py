"""The trio summary page's tables: built once from the canonical tables, read back whole.

The page used to reduce ``quality.tsv`` -- one row per allele -- and
``accuracy.tsv`` inside its cells on every render. These tests hold the
builder to the reductions the page draws and the reading side to its three
promises: the rows come back with the types they were written with, a table
that is missing or of another schema is a refusal naming the build command
rather than an exception or an empty figure, and an input that changed after
the build is reported as such.
"""

from __future__ import annotations

import csv
import dataclasses
import json
import os
import random
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord, load_accuracy_tsv, write_accuracy_tsv
from snp_pipeline.benchmark.mendelian import MendelianRecord, write_mendelian_tsv
from snp_pipeline.benchmark.quality import QualityRecord, load_quality_tsv, write_quality_tsv
from snp_pipeline.reporting.quality import summarize_quality_boxplot
from snp_pipeline.reporting.trio_summary import (
    accuracy_point_run_ids,
    accuracy_trend_rows,
    caller_output_trend_rows,
    match_pareto_rows,
)
from snp_pipeline.reporting.trio_summary_tables import (
    TRIO_SUMMARY_CALLERS,
    TRIO_SUMMARY_TABLE_SPECS,
    TRIO_SUMMARY_TABLES_COMMAND,
    TrioSummaryInputs,
    build_trio_summary_tables,
    default_trio_summary_inputs,
    load_trio_summary_tables,
    main,
    qual_boxplot_summary_from_rows,
    select_rows,
)

SAMPLES = (("HG002", "child"), ("HG003", "father"), ("HG004", "mother"))
CALLERS = ("freebayes", "gatk", "deepvariant", "join_per_sample")
# The run that called the trio over one shared BED: its Mendelian rows, and the
# hap.py accuracy of the same calls over the same BED in its own tables.
TRIO_RUN = "trio_common_100"
TRIO_STRATUM = "GIAB_TRIO_COMMON"
SWEEP_STRATUM = "GIAB_CONFIDENT_SELECTED_100"


def _tables(root: Path) -> Path:
    """The trio benchmark's tables directory of a results root under ``root``."""
    tables = root / "results" / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    return tables


def _pareto_accuracy_path(tables: Path) -> Path:
    """Where the trio run's own accuracy table sits beside the trio benchmark's tables."""
    return tables.parent.parent / TRIO_RUN / "tables" / "accuracy.tsv"


def _pareto_accuracy_records(
    *, region_stratum: str = TRIO_STRATUM, run_id: str = TRIO_RUN
) -> list[AccuracyRecord]:
    """The trio run's accuracy at 300x: F1 distinct from the sweep's, per caller."""
    records = []
    for index, caller in enumerate((*CALLERS, "join_per_sample_no_dust")):
        for sample_id, role in SAMPLES:
            for variant_type in ("SNP", "INDEL"):
                for filter_mode in ("PASS", "ALL"):
                    fn = 1 + index
                    records.append(
                        AccuracyRecord(
                            run_id=run_id,
                            caller=caller,
                            sample_id=sample_id,
                            family_role=role,
                            variant_type=variant_type,
                            region_stratum=region_stratum,
                            filter_mode=filter_mode,
                            coverage=300.0,
                            replicate=1,
                            truth_tp=200 - fn,
                            query_tp=200 - fn,
                            fp=index,
                            fn=fn,
                        )
                    )
    return records
GQ_SUMMARY_COLUMNS = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "gq_bin",
    "dp_bin",
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    "mean_gq",
    "mean_dp",
)


def _write_inputs(
    tables: Path, *, mendelian: bool = True, gq: bool = True, pareto_accuracy: bool = True
) -> None:
    # The trio run's accuracy is written beside these tables, so they must be
    # a results root's own: never a directory whose grandparent is shared.
    assert tables.parent.name == "trio_benchmark", tables
    generator = random.Random(7)
    accuracy = []
    for index, caller in enumerate(CALLERS):
        for coverage in (10.0, 300.0):
            replicates = (1, 2) if coverage == 10.0 else (1,)
            for replicate in replicates:
                for sample_id, role in SAMPLES:
                    for variant_type in ("SNP", "INDEL"):
                        for filter_mode in ("PASS", "ALL"):
                            fn = generator.randint(1, 30)
                            accuracy.append(
                                AccuracyRecord(
                                    run_id=f"coverage_{sample_id.lower()}_{coverage:g}x",
                                    caller=caller,
                                    sample_id=sample_id,
                                    family_role=role,
                                    variant_type=variant_type,
                                    region_stratum="GIAB_CONFIDENT_SELECTED_100",
                                    filter_mode=filter_mode,
                                    coverage=coverage,
                                    replicate=replicate,
                                    truth_tp=100 - fn,
                                    query_tp=100 - fn,
                                    fp=2 + index,
                                    fn=fn,
                                    genotype_concordance=None if index == 0 else 0.99,
                                )
                            )
    # A caller the page does not report: it must not reach any table.
    accuracy.append(
        AccuracyRecord(
            run_id="coverage_hg002_10x",
            caller="join_per_sample_no_dust",
            sample_id="HG002",
            family_role="child",
            variant_type="SNP",
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            coverage=10.0,
            replicate=1,
            truth_tp=50,
            query_tp=50,
            fp=1,
            fn=50,
        )
    )
    write_accuracy_tsv(accuracy, tables / "accuracy.tsv")

    quality = []
    position = 0
    for caller in CALLERS:
        for coverage in (10.0, 300.0):
            for variant_type in ("SNP", "INDEL"):
                for index in range(60):
                    position += 1
                    quality.append(
                        QualityRecord(
                            run_id=f"coverage_hg002_{coverage:g}x_seed{42 + index % 2}",
                            caller=caller,
                            sample_id=SAMPLES[index % 3][0],
                            coverage=coverage,
                            variant_type=variant_type,
                            status="FP" if index % 6 == 0 else "TP",
                            qual=0.0 if index % 29 == 0 else round(
                                generator.lognormvariate(3.0, 1.1), 2
                            ),
                            truth_total=100,
                            chrom="chr1",
                            pos=position,
                            ref="A",
                            alt="C" if variant_type == "SNP" else "AT",
                        )
                    )
    # A caller the page does not report, as in accuracy.tsv above; CALLER_ORDER
    # names it, so only the builder's caller filter keeps it out.
    for index in range(20):
        position += 1
        quality.append(
            QualityRecord(
                run_id="coverage_hg002_10x_seed42",
                caller="join_per_sample_no_dust",
                sample_id="HG002",
                coverage=10.0,
                variant_type="SNP",
                status="TP" if index % 4 else "FP",
                qual=float(index),
                truth_total=100,
                chrom="chr1",
                pos=position,
                ref="A",
                alt="C",
            )
        )
    write_quality_tsv(quality, tables / "quality.tsv")

    if mendelian:
        write_mendelian_tsv(
            [
                MendelianRecord(
                    run_id=TRIO_RUN,
                    caller=caller,
                    region_stratum=TRIO_STRATUM,
                    filter_mode=filter_mode,
                    coverage=300.0,
                    replicate=1,
                    variant_type=variant_type,
                    total_sites=1_000,
                    testable_sites=1_000,
                    skipped_missing_gt=0,
                    skipped_non_diploid_gt=0,
                    mendelian_ok=1_000 - (index + 1),
                    mendelian_violation=index + 1,
                    apparent_denovo=index + 1,
                    hom_alt_missing_parental_transmission=0,
                    inherited_allele_combination_invalid=0,
                )
                for index, caller in enumerate(CALLERS)
                for variant_type in ("SNP", "INDEL", "ALL")
                for filter_mode in ("PASS", "ALL")
            ],
            tables / "mendelian.tsv",
        )
    if pareto_accuracy:
        path = _pareto_accuracy_path(tables)
        path.parent.mkdir(parents=True, exist_ok=True)
        write_accuracy_tsv(_pareto_accuracy_records(), path)
    if gq:
        with (tables / "genotype_quality_summary.tsv").open("w", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=GQ_SUMMARY_COLUMNS, delimiter="\t")
            writer.writeheader()
            for caller in CALLERS:
                for coverage in (10.0, 300.0):
                    for variant_type in ("SNP", "INDEL"):
                        writer.writerow(
                            {
                                "schema_version": "giab-genotype-quality-summary-v1",
                                "run_id": f"coverage_hg002_{coverage:g}x",
                                "sample_id": "HG002",
                                "coverage": coverage,
                                "caller": caller,
                                "variant_type": variant_type,
                                **dict.fromkeys(
                                    ("genotype_status", "zygosity", "gq_source", "gq_bin"),
                                    "ALL",
                                ),
                                "dp_bin": "ALL",
                                "genotype_count": 10,
                                "gq_observed_count": 10,
                                "dp_observed_count": 10,
                                "gq_native_count": 10,
                                "gq_estimated_from_gl_count": 0,
                                "gq_estimated_from_pl_count": 0,
                                "gq_missing_count": 0,
                                "mean_gq": 30.0 + coverage / 10,
                                "mean_dp": coverage / 3,
                            }
                        )


@pytest.fixture
def built(tmp_path: Path) -> Path:
    tables = _tables(tmp_path)
    _write_inputs(tables)
    build_trio_summary_tables(default_trio_summary_inputs(tables), tables, command=["test"])
    return tables


def test_every_table_is_written_with_its_schema_version_and_a_sidecar(built: Path) -> None:
    for spec in TRIO_SUMMARY_TABLE_SPECS.values():
        path = built / spec.filename
        with path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rows, spec.key
        assert {row["schema_version"] for row in rows} == {spec.schema_version}
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        assert sidecar["schema_version"] == spec.schema_version
        assert sidecar["rows"] == len(rows)
        assert sidecar["columns"] == list(spec.fieldnames)
        assert sidecar["parameters"]["callers"] == list(TRIO_SUMMARY_CALLERS)
        for fingerprint in sidecar["inputs"].values():
            assert set(fingerprint) >= {"path", "present", "size_bytes", "mtime_ns", "sha256"}
            assert fingerprint["present"] is True
            assert len(fingerprint["sha256"]) == 64


def test_a_table_records_only_the_inputs_it_is_built_from(built: Path) -> None:
    def inputs_of(key: str) -> set[str]:
        spec = TRIO_SUMMARY_TABLE_SPECS[key]
        sidecar = json.loads((built / f"{spec.filename}.metadata.json").read_text())
        return set(sidecar["inputs"])

    assert inputs_of("qual_boxplot") == {"quality"}
    assert inputs_of("accuracy_trend") == {"accuracy"}
    assert inputs_of("pareto") == {"accuracy", "pareto_accuracy", "mendelian"}
    assert inputs_of("pareto_missing") == {"accuracy", "pareto_accuracy", "mendelian"}
    assert inputs_of("gq_dp_trend") == {"genotype_quality_summary"}


def test_the_build_is_deterministic(built: Path, tmp_path: Path) -> None:
    again = tmp_path / "again"
    build_trio_summary_tables(default_trio_summary_inputs(built), again, command=["test"])

    for spec in TRIO_SUMMARY_TABLE_SPECS.values():
        assert (again / spec.filename).read_bytes() == (built / spec.filename).read_bytes()


def test_the_accuracy_trend_table_is_every_selection_of_the_page(built: Path) -> None:
    records = [
        record
        for record in load_accuracy_tsv(built / "accuracy.tsv")
        if record.caller in TRIO_SUMMARY_CALLERS
    ]
    tables = load_trio_summary_tables(built)

    for variant_type in ("SNP", "INDEL"):
        for filter_mode in ("PASS", "ALL"):
            selection = {
                "variant_type": variant_type,
                "region_stratum": "GIAB_CONFIDENT_SELECTED_100",
                "filter_mode": filter_mode,
            }
            selected = [
                record
                for record in records
                if (record.variant_type, record.region_stratum, record.filter_mode)
                == tuple(selection.values())
            ]
            expected = accuracy_trend_rows(selected, callers=TRIO_SUMMARY_CALLERS)
            loaded = select_rows(tables.rows("accuracy_trend"), **selection)
            assert _approx_rows(loaded) == _approx_rows(expected)
            assert _approx_rows(select_rows(tables.rows("caller_output_trend"), **selection)) == (
                _approx_rows(caller_output_trend_rows(selected, callers=TRIO_SUMMARY_CALLERS))
            )
    assert not any(
        row["caller"] == "join_per_sample_no_dust" for row in tables.rows("accuracy_trend")
    )


def _approx_rows(rows):
    return [
        {key: pytest.approx(value) if isinstance(value, float) else value for key, value in row.items()}
        for row in rows
    ]


def test_a_missing_genotype_concordance_comes_back_as_none(built: Path) -> None:
    rows = load_trio_summary_tables(built).rows("accuracy_trend")

    assert {row["genotype_concordance"] for row in rows if row["caller"] == "freebayes"} == {None}
    assert all(isinstance(row["sample_count"], int) for row in rows)
    assert all(isinstance(row["f1"], float) for row in rows)


def _expected_pareto(records, mendelian_records, *, variant_type, filter_mode, stratum,
                     mendelian_region_stratum=None):
    selected = [
        record
        for record in records
        if record.caller in TRIO_SUMMARY_CALLERS
        and (record.variant_type, record.region_stratum, record.filter_mode)
        == (variant_type, stratum, filter_mode)
    ]
    return match_pareto_rows(
        accuracy_trend_rows(selected, callers=TRIO_SUMMARY_CALLERS),
        mendelian_records,
        variant_type=variant_type,
        filter_mode=filter_mode,
        region_stratum=stratum,
        mendelian_region_stratum=mendelian_region_stratum,
        point_run_ids=accuracy_point_run_ids(selected),
    )


def test_the_pareto_reads_the_accuracy_of_the_run_that_produced_the_mendelian_rows(
    built: Path,
) -> None:
    """Both axes are the trio run's calls over its BED, not the sweep's per-sample regions."""
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv

    tables = load_trio_summary_tables(built)
    mendelian_records = load_mendelian_tsv(built / "mendelian.tsv")
    pareto_records = load_accuracy_tsv(_pareto_accuracy_path(built))

    for variant_type in ("SNP", "INDEL"):
        for filter_mode in ("PASS", "ALL"):
            expected, expected_missing = _expected_pareto(
                pareto_records,
                mendelian_records,
                variant_type=variant_type,
                filter_mode=filter_mode,
                stratum=TRIO_STRATUM,
            )
            assert len(expected) == len(CALLERS) and expected_missing == []
            selection = {
                "variant_type": variant_type,
                "region_stratum": TRIO_STRATUM,
                "filter_mode": filter_mode,
            }
            loaded = select_rows(tables.rows("pareto"), **selection)
            assert {row["accuracy_input"] for row in loaded} == {"pareto_accuracy"}
            assert _approx_rows(
                [{k: v for k, v in row.items() if k != "accuracy_input"} for row in loaded]
            ) == _approx_rows(expected)
    assert {row["region_stratum"] for row in tables.rows("pareto")} == {TRIO_STRATUM}
    assert {row["run_ids"] for row in tables.rows("pareto")} == {TRIO_RUN}


def test_the_sweep_points_are_listed_without_a_mendelian_row_and_say_why(built: Path) -> None:
    """The sweep's 10x has no Mendelian row; its 300x is over other regions and runs."""
    tables = load_trio_summary_tables(built)
    selection = {
        "variant_type": "SNP",
        "region_stratum": SWEEP_STRATUM,
        "filter_mode": "PASS",
    }

    missing = select_rows(tables.rows("pareto_missing"), **selection)

    assert select_rows(tables.rows("pareto"), **selection) == []
    assert {row["accuracy_input"] for row in missing} == {"accuracy"}
    by_coverage = {}
    for row in missing:
        by_coverage.setdefault(row["coverage"], []).append(row["reason"])
    assert set(by_coverage) == {"10x", "300x"}
    assert all("shared BED" in reason for reason in by_coverage["10x"])
    assert all(
        "different regions" in reason and TRIO_STRATUM in reason
        for reason in by_coverage["300x"]
    )
    assert len(missing) == 2 * len(CALLERS)


def test_the_pareto_pairs_two_labels_only_when_they_are_declared_the_same_regions(
    tmp_path: Path,
) -> None:
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv

    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    write_accuracy_tsv(
        _pareto_accuracy_records(region_stratum="GIAB_CONFIDENT_TRIO_COMMON_100"),
        _pareto_accuracy_path(tables_dir),
    )
    inputs = default_trio_summary_inputs(tables_dir)

    build_trio_summary_tables(inputs, tables_dir, command=["t"])
    undeclared = load_trio_summary_tables(tables_dir)
    build_trio_summary_tables(
        inputs,
        tables_dir,
        command=["t"],
        pareto_same_regions={"GIAB_CONFIDENT_TRIO_COMMON_100": TRIO_STRATUM},
    )
    declared = load_trio_summary_tables(tables_dir)

    assert undeclared.rows("pareto") == []
    trio_gaps = [
        row
        for row in undeclared.rows("pareto_missing")
        if row["accuracy_input"] == "pareto_accuracy"
    ]
    assert trio_gaps and all("different regions" in row["reason"] for row in trio_gaps)
    expected, _ = _expected_pareto(
        load_accuracy_tsv(_pareto_accuracy_path(tables_dir)),
        load_mendelian_tsv(tables_dir / "mendelian.tsv"),
        variant_type="SNP",
        filter_mode="PASS",
        stratum="GIAB_CONFIDENT_TRIO_COMMON_100",
        mendelian_region_stratum=TRIO_STRATUM,
    )
    loaded = select_rows(
        declared.rows("pareto"),
        variant_type="SNP",
        region_stratum="GIAB_CONFIDENT_TRIO_COMMON_100",
        filter_mode="PASS",
        accuracy_input="pareto_accuracy",
    )
    assert expected and _approx_rows(loaded) == _approx_rows(expected)
    assert {row["region_pairing"] for row in loaded} == {"declared same regions"}
    sidecar = declared.tables["pareto"].metadata
    assert sidecar["parameters"]["pareto_same_regions"] == [
        {
            "accuracy_region_stratum": "GIAB_CONFIDENT_TRIO_COMMON_100",
            "mendelian_region_stratum": TRIO_STRATUM,
        }
    ]
    assert sidecar["build_id"] != undeclared.tables["pareto"].metadata["build_id"]


def test_the_pareto_accuracy_defaults_to_the_tables_of_the_mendelian_run(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    assert default_trio_summary_inputs(tables_dir).pareto_accuracy is None
    _write_inputs(tables_dir)

    assert default_trio_summary_inputs(tables_dir).pareto_accuracy == (
        tmp_path / "results" / TRIO_RUN / "tables" / "accuracy.tsv"
    )


def test_mendelian_rows_of_several_runs_leave_the_pareto_accuracy_to_be_named(
    tmp_path: Path, capsys
) -> None:
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv

    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    records = load_mendelian_tsv(tables_dir / "mendelian.tsv")
    write_mendelian_tsv(
        [*records, dataclasses.replace(records[0], run_id="another_trio_run")],
        tables_dir / "mendelian.tsv",
    )

    assert default_trio_summary_inputs(tables_dir).pareto_accuracy is None
    assert main(["--tables-dir", str(tables_dir)]) == 2
    assert "TRIO_SUMMARY_PARETO_ACCURACY_AMBIGUOUS" in capsys.readouterr().err
    assert not (tables_dir / TRIO_SUMMARY_TABLE_SPECS["pareto"].filename).exists()
    named = tmp_path / "named_accuracy.tsv"
    write_accuracy_tsv(_pareto_accuracy_records(), named)
    assert main(["--tables-dir", str(tables_dir), "--pareto-accuracy", str(named)]) == 0
    sidecar = json.loads(
        (tables_dir / f"{TRIO_SUMMARY_TABLE_SPECS['pareto'].filename}.metadata.json").read_text()
    )
    assert sidecar["inputs"]["pareto_accuracy"]["path"] == str(named.resolve())


def test_the_pareto_accuracy_is_recorded_on_the_pareto_tables_only(built: Path) -> None:
    def inputs_of(key: str) -> dict:
        spec = TRIO_SUMMARY_TABLE_SPECS[key]
        return json.loads((built / f"{spec.filename}.metadata.json").read_text())["inputs"]

    recorded = inputs_of("pareto")["pareto_accuracy"]
    assert recorded["path"] == str(_pareto_accuracy_path(built).resolve())
    assert recorded["present"] is True
    for key in TRIO_SUMMARY_TABLE_SPECS:
        if key not in {"pareto", "pareto_missing"}:
            assert "pareto_accuracy" not in inputs_of(key), key


def test_a_changed_pareto_accuracy_is_named_stale_on_the_pareto_only(built: Path) -> None:
    path = _pareto_accuracy_path(built)
    text = path.read_text(encoding="utf-8")
    path.write_text(text + text.splitlines()[-1] + "\n", encoding="utf-8")

    tables = load_trio_summary_tables(built)

    for key in ("pareto", "pareto_missing"):
        [note] = tables.stale_notes_for(key)
        assert "accuracy.tsv" in note and "changed" in note
    assert tables.stale_notes_for("accuracy_trend") == ()


def test_the_pareto_accuracy_given_as_the_trend_accuracy_is_paired_once(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    defaults = default_trio_summary_inputs(tables_dir)
    inputs = dataclasses.replace(defaults, pareto_accuracy=defaults.accuracy)

    build_trio_summary_tables(inputs, tables_dir, command=["t"])
    tables = load_trio_summary_tables(tables_dir, inputs=inputs)

    keys = [
        (row["variant_type"], row["region_stratum"], row["filter_mode"], row["caller"],
         row["coverage"])
        for row in tables.rows("pareto_missing")
    ]
    assert keys and len(keys) == len(set(keys))
    assert {row["accuracy_input"] for row in tables.rows("pareto_missing")} == {
        "pareto_accuracy"
    }


@pytest.mark.parametrize(
    ("values", "fragment"),
    [
        (["NO_EQUALS_SIGN"], "ACCURACY_STRATUM=MENDELIAN_STRATUM"),
        (["=GIAB_TRIO_COMMON"], "ACCURACY_STRATUM=MENDELIAN_STRATUM"),
        (["A=B", "A=C"], "A"),
    ],
)
def test_a_malformed_same_regions_declaration_is_a_typed_error(values, fragment) -> None:
    from snp_pipeline.errors import InputValidationError
    from snp_pipeline.reporting.trio_summary_tables import parse_pareto_same_regions

    with pytest.raises(InputValidationError, match=fragment) as error:
        parse_pareto_same_regions(values)
    assert error.value.code == "TRIO_SUMMARY_SAME_REGIONS_INVALID"


def test_the_command_line_declares_the_same_regions(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    write_accuracy_tsv(
        _pareto_accuracy_records(region_stratum="GIAB_CONFIDENT_TRIO_COMMON_100"),
        _pareto_accuracy_path(tables_dir),
    )

    assert main(
        [
            "--tables-dir",
            str(tables_dir),
            "--pareto-same-regions",
            f"GIAB_CONFIDENT_TRIO_COMMON_100={TRIO_STRATUM}",
        ]
    ) == 0
    assert main(["--tables-dir", str(tables_dir), "--pareto-same-regions", "broken"]) == 2

    rows = load_trio_summary_tables(tables_dir).rows("pareto")
    assert rows and {row["region_pairing"] for row in rows} == {"declared same regions"}


def test_tables_of_the_previous_pareto_schema_are_refused_and_the_rest_stale(
    built: Path,
) -> None:
    """Tables built before the Pareto read the trio run's accuracy say so on the page."""
    import snp_pipeline.reporting.trio_summary_tables as module

    old_versions = {
        **module.builder_fingerprint()["schema_versions"],
        "pareto": "giab-trio-summary-pareto-v1",
        "pareto_missing": "giab-trio-summary-pareto-missing-v1",
    }
    for key, spec in TRIO_SUMMARY_TABLE_SPECS.items():
        path = built / spec.filename
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        _edit_sidecar(path, builder={**sidecar["builder"], "schema_versions": old_versions})
    for key in ("pareto", "pareto_missing"):
        _edit_sidecar(built / TRIO_SUMMARY_TABLE_SPECS[key].filename,
                      schema_version=old_versions[key])

    tables = load_trio_summary_tables(built)

    for key in ("pareto", "pareto_missing"):
        assert tables.rows(key) == []
        assert old_versions[key] in tables.problem(key)
    [note] = tables.stale_notes_for("accuracy_trend")
    assert "schema versions" in note


def test_the_qual_boxplot_comes_back_as_the_summary_it_was_built_from(built: Path) -> None:
    records = [
        record
        for record in load_quality_tsv(built / "quality.tsv")
        if record.caller in TRIO_SUMMARY_CALLERS
    ]
    tables = load_trio_summary_tables(built)

    for variant_type in ("SNP", "INDEL"):
        for y_scale in ("linear", "log"):
            loaded = qual_boxplot_summary_from_rows(
                tables.rows("qual_boxplot"),
                tables.rows("qual_boxplot_fliers"),
                tables.rows("qual_boxplot_axes"),
                variant_type=variant_type,
                y_scale=y_scale,
            )
            assert loaded == summarize_quality_boxplot(
                records, variant_type=variant_type, log_y=y_scale == "log"
            )
    assert (
        qual_boxplot_summary_from_rows(
            tables.rows("qual_boxplot"),
            tables.rows("qual_boxplot_fliers"),
            tables.rows("qual_boxplot_axes"),
            variant_type="MNP",
            y_scale="linear",
        )
        is None
    )


def test_the_box_plot_table_says_what_its_statistics_are_of(built: Path) -> None:
    """Log-scale rows are statistics of the drawn values, and say so with the count moved."""
    tables = load_trio_summary_tables(built)
    boxes = tables.rows("qual_boxplot")
    axes = tables.rows("qual_boxplot_axes")

    linear = [row for row in boxes if row["y_scale"] == "linear"]
    log = [row for row in boxes if row["y_scale"] == "log"]
    assert {row["statistics_of"] for row in linear} == {"QUAL as called"}
    [floor] = {row["log_floor"] for row in axes if row["variant_type"] == "SNP"}
    assert {row["statistics_of"] for row in log if row["variant_type"] == "SNP"} == {
        f"QUAL as drawn on the log axis: values below {floor:g} at {floor:g}"
    }
    assert all(row["values_at_log_floor"] == 0 for row in linear)
    assert sum(row["values_at_log_floor"] for row in log) > 0
    assert all(row["values_below_log_floor"] >= 0 for row in axes)
    assert TRIO_SUMMARY_TABLE_SPECS["qual_boxplot"].schema_version.endswith("-v2")
    assert TRIO_SUMMARY_TABLE_SPECS["qual_boxplot_axes"].schema_version.endswith("-v2")


def test_no_table_carries_a_caller_the_page_does_not_report(built: Path) -> None:
    tables = load_trio_summary_tables(built)

    for key in TRIO_SUMMARY_TABLE_SPECS:
        callers = {row["caller"] for row in tables.rows(key)}
        assert callers, key
        assert callers <= set(TRIO_SUMMARY_CALLERS), (key, callers)


def test_each_input_records_how_many_rows_the_summary_read_from_it(built: Path) -> None:
    tables = load_trio_summary_tables(built)
    reported = set(TRIO_SUMMARY_CALLERS)

    def count(name: str) -> int:
        with (built / name).open(encoding="utf-8", newline="") as handle:
            return sum(row["caller"] in reported for row in csv.DictReader(handle, delimiter="\t"))

    assert tables.input_state("accuracy")["records"] == count("accuracy.tsv") > 0
    assert tables.input_state("accuracy")["samples"] == 3
    assert tables.input_state("quality")["records"] == count("quality.tsv") > 0
    assert tables.input_state("mendelian")["records"] == count("mendelian.tsv") > 0
    with _pareto_accuracy_path(built).open(encoding="utf-8", newline="") as handle:
        pareto_count = sum(
            row["caller"] in reported for row in csv.DictReader(handle, delimiter="\t")
        )
    assert tables.input_state("pareto_accuracy")["records"] == pareto_count > 0
    assert tables.input_state("pareto_accuracy")["samples"] == 3
    assert (
        tables.input_state("genotype_quality_summary")["records"]
        == count("genotype_quality_summary.tsv")
        > 0
    )


def test_counts_come_back_with_the_types_they_were_built_with(built: Path) -> None:
    """A mean count that is whole is an int, as the page's reduction made it: no "123.0"."""
    from snp_pipeline.reporting.export import rows_to_tsv_bytes

    records = [
        record
        for record in load_accuracy_tsv(built / "accuracy.tsv")
        if record.caller in TRIO_SUMMARY_CALLERS
        and (record.variant_type, record.filter_mode) == ("SNP", "PASS")
    ]
    selection = {
        "variant_type": "SNP",
        "region_stratum": "GIAB_CONFIDENT_SELECTED_100",
        "filter_mode": "PASS",
    }
    tables = load_trio_summary_tables(built)
    for key, build in (
        ("accuracy_trend", accuracy_trend_rows),
        ("caller_output_trend", caller_output_trend_rows),
    ):
        expected = build(records, callers=TRIO_SUMMARY_CALLERS)
        loaded = select_rows(tables.rows(key), **selection)
        assert [{k: type(v) for k, v in row.items()} for row in loaded] == [
            {k: type(v) for k, v in row.items()} for row in expected
        ], key
    single = [row for row in select_rows(tables.rows("accuracy_trend"), **selection)
              if row["replicate_count"] == 1]
    assert single and all(isinstance(row["fp"], int) for row in single)
    downloaded = rows_to_tsv_bytes(single).decode("utf-8").splitlines()
    fp_column = downloaded[0].split("\t").index("fp")
    assert all("." not in line.split("\t")[fp_column] for line in downloaded[1:])


def test_a_selection_drops_the_columns_it_selected_on() -> None:
    rows = [
        {"variant_type": "SNP", "filter_mode": "PASS", "caller": "gatk"},
        {"variant_type": "INDEL", "filter_mode": "PASS", "caller": "gatk"},
    ]

    assert select_rows(rows, variant_type="SNP", filter_mode="PASS") == [{"caller": "gatk"}]


def test_a_missing_summary_is_a_refusal_that_names_the_build_command(tmp_path: Path) -> None:
    tables = load_trio_summary_tables(tmp_path)

    for key in TRIO_SUMMARY_TABLE_SPECS:
        assert tables.rows(key) == []
        problem = tables.problem(key)
        assert problem is not None
        assert TRIO_SUMMARY_TABLE_SPECS[key].filename in problem
        assert TRIO_SUMMARY_TABLES_COMMAND in problem
    assert tables.stale_notes == ()


def _rewrite_consistently(path: Path, text: str) -> None:
    """Replace a table's text and update its sidecar's checksum and row count to match.

    A table that is wrong but agrees with its sidecar is what the checks
    after the integrity check exist for.
    """
    import hashlib

    path.write_text(text, encoding="utf-8")
    sidecar_path = Path(f"{path}.metadata.json")
    sidecar = json.loads(sidecar_path.read_text(encoding="utf-8"))
    sidecar["sha256"] = hashlib.sha256(text.encode("utf-8")).hexdigest()
    sidecar["rows"] = len(text.splitlines()) - 1
    sidecar_path.write_text(json.dumps(sidecar), encoding="utf-8")


def _edit_sidecar(path: Path, **changes: object) -> None:
    sidecar_path = Path(f"{path}.metadata.json")
    sidecar = json.loads(sidecar_path.read_text(encoding="utf-8"))
    for key, value in changes.items():
        if value is None:
            sidecar.pop(key, None)
        else:
            sidecar[key] = value
    sidecar_path.write_text(json.dumps(sidecar), encoding="utf-8")


def _only_refused(tables, key: str, *phrases: str) -> None:
    assert tables.rows(key) == []
    problem = tables.problem(key)
    assert problem is not None
    for phrase in phrases:
        assert phrase in problem, problem
    assert TRIO_SUMMARY_TABLES_COMMAND in problem
    for other in TRIO_SUMMARY_TABLE_SPECS:
        if other != key:
            assert tables.problem(other) is None, other


def test_a_row_of_another_schema_version_is_refused_not_read(built: Path) -> None:
    spec = TRIO_SUMMARY_TABLE_SPECS["accuracy_trend"]
    path = built / spec.filename
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    lines[3] = lines[3].replace(spec.schema_version, "giab-other-v0")
    _rewrite_consistently(path, "".join(lines))

    _only_refused(load_trio_summary_tables(built), "accuracy_trend", "giab-other-v0", "line 4")


def test_a_sidecar_of_another_schema_version_is_refused(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["pareto"].filename
    _edit_sidecar(path, schema_version="giab-other-v0")

    _only_refused(load_trio_summary_tables(built), "pareto", "giab-other-v0")


def test_a_table_whose_header_is_not_its_schemas_is_refused(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["gq_dp_trend"].filename
    text = path.read_text(encoding="utf-8")
    _rewrite_consistently(path, text.replace("mean_gq", "mean_genotype_quality", 1))

    _only_refused(load_trio_summary_tables(built), "gq_dp_trend", "columns")


def test_a_row_with_a_field_too_many_or_too_few_is_refused(built: Path) -> None:
    for key, edit in (("accuracy_trend", "\textra"), ("caller_output_trend", None)):
        path = built / TRIO_SUMMARY_TABLE_SPECS[key].filename
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        if edit is None:
            lines[2] = "\t".join(lines[2].split("\t")[:5]) + "\n"
        else:
            lines[2] = lines[2].rstrip("\n") + edit + "\n"
        _rewrite_consistently(path, "".join(lines))

    tables = load_trio_summary_tables(built)

    for key in ("accuracy_trend", "caller_output_trend"):
        assert tables.rows(key) == []
        assert "line 3" in tables.problem(key), tables.problem(key)


def test_a_table_cut_mid_line_is_refused_not_raised(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["qual_boxplot"].filename
    text = path.read_text(encoding="utf-8")
    path.write_text(text[: len(text) // 2], encoding="utf-8")

    _only_refused(load_trio_summary_tables(built), "qual_boxplot", "checksum")


def test_a_table_cut_at_a_line_boundary_is_refused(built: Path) -> None:
    """Whole lines missing parse cleanly; only the sidecar can tell."""
    path = built / TRIO_SUMMARY_TABLE_SPECS["qual_boxplot_fliers"].filename
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    path.write_text("".join(lines[:-3]), encoding="utf-8")

    _only_refused(load_trio_summary_tables(built), "qual_boxplot_fliers", "checksum")


def test_a_row_count_that_disagrees_with_the_sidecar_is_refused(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["pareto_missing"].filename
    sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
    _edit_sidecar(path, rows=sidecar["rows"] + 1)

    _only_refused(load_trio_summary_tables(built), "pareto_missing", "rows")


@pytest.mark.parametrize(
    "sidecar_text", ["[1, 2]", '"a string"', "null"], ids=["list", "string", "null"]
)
def test_a_sidecar_that_is_not_a_json_object_is_refused(built: Path, sidecar_text: str) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["accuracy_trend"].filename
    Path(f"{path}.metadata.json").write_text(sidecar_text, encoding="utf-8")

    _only_refused(load_trio_summary_tables(built), "accuracy_trend", "JSON object")


def test_a_sidecar_that_records_no_inputs_is_refused_not_taken_as_fresh(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["accuracy_trend"].filename
    _edit_sidecar(path, inputs=None)

    _only_refused(load_trio_summary_tables(built), "accuracy_trend", "inputs")


def test_an_unreadable_input_is_a_note_not_an_exception(built: Path) -> None:
    quality = built / "quality.tsv"
    stat = quality.stat()
    os.utime(quality, ns=(stat.st_atime_ns, stat.st_mtime_ns + 5_000_000_000))
    quality.chmod(0)
    try:
        if os.access(quality, os.R_OK):
            pytest.skip("running with permissions that read any file")
        tables = load_trio_summary_tables(built)
    finally:
        quality.chmod(0o644)

    [note] = tables.stale_notes_for("qual_boxplot")
    assert "quality.tsv" in note and "could not be read" in note
    assert tables.stale_notes_for("accuracy_trend") == ()
    assert tables.problem("qual_boxplot") is None


def test_a_box_plot_axis_row_missing_a_range_is_a_typed_refusal(built: Path) -> None:
    from snp_pipeline.errors import ReportingError

    tables = load_trio_summary_tables(built)
    axes = [row for row in tables.rows("qual_boxplot_axes") if row["y_range"] != "full"]

    with pytest.raises(ReportingError, match="full") as error:
        qual_boxplot_summary_from_rows(
            tables.rows("qual_boxplot"),
            tables.rows("qual_boxplot_fliers"),
            axes,
            variant_type="SNP",
            y_scale="linear",
        )
    assert error.value.code == "TRIO_SUMMARY_QUAL_AXIS_MISSING"


def test_each_table_is_replaced_whole_and_before_its_sidecar(
    tmp_path: Path, monkeypatch
) -> None:
    """A reader never sees half a table, and never a new sidecar over an old table."""
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    replaced: list[tuple[str, str]] = []
    real_replace = os.replace

    def recording_replace(source, target):
        replaced.append((Path(source).name, Path(target).name))
        real_replace(source, target)

    monkeypatch.setattr(os, "replace", recording_replace)

    build_trio_summary_tables(default_trio_summary_inputs(tables_dir), tables_dir, command=["t"])

    targets = [target for _source, target in replaced]
    for spec in TRIO_SUMMARY_TABLE_SPECS.values():
        assert spec.filename in targets
        sidecar = f"{spec.filename}.metadata.json"
        assert targets.index(spec.filename) < targets.index(sidecar)
    assert all(source != target for source, target in replaced)
    leftovers = {path.name for path in tables_dir.iterdir()} - set(targets) - {
        "accuracy.tsv",
        "quality.tsv",
        "mendelian.tsv",
        "genotype_quality_summary.tsv",
    }
    assert leftovers == set()


def test_an_absent_input_gives_empty_tables_that_say_it_was_absent(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir, mendelian=False, gq=False)

    build_trio_summary_tables(default_trio_summary_inputs(tables_dir), tables_dir, command=["t"])
    tables = load_trio_summary_tables(tables_dir)

    assert tables.problem("gq_dp_trend") is None
    assert tables.rows("gq_dp_trend") == []
    assert tables.input_state("genotype_quality_summary")["present"] is False
    assert tables.input_state("mendelian")["present"] is False
    # No Mendelian run to take the Pareto's accuracy from: recorded as unnamed.
    assert tables.input_state("pareto_accuracy")["present"] is False
    assert tables.input_state("pareto_accuracy")["path"] is None
    assert tables.rows("pareto") == []
    assert all(
        "mendelian.tsv" in row["reason"] for row in tables.rows("pareto_missing")
    )
    assert tables.input_state("accuracy")["records"] > 0


def test_an_input_touched_but_unchanged_is_not_stale(built: Path) -> None:
    quality = built / "quality.tsv"
    stat = quality.stat()
    os.utime(quality, ns=(stat.st_atime_ns, stat.st_mtime_ns + 5_000_000_000))

    assert load_trio_summary_tables(built).stale_notes == ()


def test_an_input_changed_after_the_build_is_named_stale(built: Path) -> None:
    quality = built / "quality.tsv"
    quality.write_text(quality.read_text(encoding="utf-8") + quality.read_text().splitlines()[1] + "\n")

    notes = load_trio_summary_tables(built).stale_notes

    assert len(notes) == 1
    assert "quality.tsv" in notes[0]
    assert "changed" in notes[0]
    assert TRIO_SUMMARY_TABLES_COMMAND in notes[0]


def test_a_stale_input_is_named_on_the_tables_built_from_it_only(built: Path) -> None:
    quality = built / "quality.tsv"
    quality.write_text(quality.read_text(encoding="utf-8") + quality.read_text().splitlines()[1] + "\n")

    tables = load_trio_summary_tables(built)

    assert tables.stale_notes_for("accuracy_trend") == ()
    [note] = tables.stale_notes_for("qual_boxplot")
    assert "quality.tsv" in note


def test_an_input_that_appeared_after_the_build_is_named_stale(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir, mendelian=False)
    build_trio_summary_tables(default_trio_summary_inputs(tables_dir), tables_dir, command=["t"])
    _write_inputs(tables_dir)

    notes = load_trio_summary_tables(tables_dir).stale_notes

    assert any("mendelian.tsv" in note and "exists now" in note for note in notes), notes


def test_tables_from_two_builds_are_named(built: Path, tmp_path: Path) -> None:
    other = _tables(tmp_path / "other")
    _write_inputs(other, mendelian=False)
    build_trio_summary_tables(default_trio_summary_inputs(other), other, command=["t"])
    spec = TRIO_SUMMARY_TABLE_SPECS["caller_output_trend"]
    for suffix in ("", ".metadata.json"):
        (built / f"{spec.filename}{suffix}").write_bytes(
            (other / f"{spec.filename}{suffix}").read_bytes()
        )

    notes = load_trio_summary_tables(built).stale_notes

    assert any("different builds" in note for note in notes), notes


def test_tables_from_two_builds_carry_their_own_inputs_notes(built: Path, tmp_path: Path) -> None:
    """With mixed builds, each table is checked against the inputs it records itself."""
    other = _tables(tmp_path / "other")
    _write_inputs(other)
    quality = other / "quality.tsv"
    quality.write_text(
        quality.read_text(encoding="utf-8") + quality.read_text().splitlines()[1] + "\n",
        encoding="utf-8",
    )
    build_trio_summary_tables(default_trio_summary_inputs(other), other, command=["t"])
    spec = TRIO_SUMMARY_TABLE_SPECS["qual_boxplot"]
    for suffix in ("", ".metadata.json"):
        (built / f"{spec.filename}{suffix}").write_bytes(
            (other / f"{spec.filename}{suffix}").read_bytes()
        )

    tables = load_trio_summary_tables(built)

    changed = [note for note in tables.stale_notes_for("qual_boxplot") if "quality.tsv" in note]
    assert len(changed) == 1, tables.stale_notes_for("qual_boxplot")
    assert not any("quality.tsv" in note for note in tables.stale_notes_for("qual_boxplot_axes"))
    assert any("different builds" in note for note in tables.stale_notes_for("qual_boxplot_axes"))


def test_tables_moved_with_their_inputs_are_not_stale(built: Path, tmp_path: Path) -> None:
    """A study moved, or mounted at /workspace, is the same study: inputs compare by content."""
    import shutil

    moved = tmp_path / "moved" / "results"
    shutil.copytree(built.parent.parent, moved)
    assert load_trio_summary_tables(moved / "trio_benchmark" / "tables").stale_notes == ()

    rewritten = _tables(tmp_path / "rewritten")
    for path in built.iterdir():
        (rewritten / path.name).write_bytes(path.read_bytes())
    _pareto_accuracy_path(rewritten).parent.mkdir(parents=True)
    _pareto_accuracy_path(rewritten).write_bytes(_pareto_accuracy_path(built).read_bytes())
    assert load_trio_summary_tables(rewritten).stale_notes == ()


def test_another_input_at_another_path_is_stale(built: Path) -> None:
    (built / "accuracy_with_baseline.tsv").write_text(
        (built / "accuracy.tsv").read_text(encoding="utf-8").replace("\t0.99\n", "\t0.98\n"),
        encoding="utf-8",
    )

    notes = load_trio_summary_tables(built).stale_notes_for("accuracy_trend")

    assert len(notes) == 1
    assert "accuracy_with_baseline.tsv" in notes[0]


def test_an_input_changed_without_changing_its_size_is_stale(built: Path) -> None:
    quality = built / "quality.tsv"
    text = quality.read_text(encoding="utf-8")
    stat = quality.stat()
    changed = text.replace("\tTP\t", "\tFP\t", 1)
    assert len(changed) == len(text) and changed != text
    quality.write_text(changed, encoding="utf-8")
    os.utime(quality, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))

    [note] = load_trio_summary_tables(built).stale_notes_for("qual_boxplot")
    assert "quality.tsv" in note and "changed" in note


def test_tables_written_by_another_version_of_the_builder_are_stale(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["pareto"].filename
    sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
    builder = dict(sidecar["builder"])
    builder["sources_sha256"] = "0" * 64
    _edit_sidecar(path, builder=builder)

    tables = load_trio_summary_tables(built)

    [note] = [note for note in tables.stale_notes_for("pareto") if "builder" in note]
    assert "code" in note
    assert not any("builder" in note for note in tables.stale_notes_for("accuracy_trend"))


def test_a_sidecar_without_its_builder_version_is_refused(built: Path) -> None:
    path = built / TRIO_SUMMARY_TABLE_SPECS["pareto"].filename
    _edit_sidecar(path, builder=None)

    _only_refused(load_trio_summary_tables(built), "pareto", "builder")


def test_the_build_id_changes_with_the_builder(tmp_path: Path, monkeypatch) -> None:
    import snp_pipeline.reporting.trio_summary_tables as module

    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)

    def build_id() -> str:
        build_trio_summary_tables(default_trio_summary_inputs(tables_dir), tables_dir, command=["t"])
        spec = TRIO_SUMMARY_TABLE_SPECS["pareto"]
        return json.loads((tables_dir / f"{spec.filename}.metadata.json").read_text())["build_id"]

    first = build_id()
    assert build_id() == first
    real = module.builder_fingerprint()
    for field, value in (
        ("sources_sha256", "1" * 64),
        ("schema_versions", {**real["schema_versions"], "pareto": "giab-other-v0"}),
        ("tool_versions", {**real["tool_versions"], "matplotlib": "0.0"}),
    ):
        monkeypatch.setattr(module, "builder_fingerprint", lambda f=field, v=value: {**real, f: v})
        assert build_id() != first, field
    fingerprint = real
    assert set(fingerprint) >= {"schema_versions", "sources_sha256", "tool_versions"}
    assert fingerprint["schema_versions"] == {
        key: spec.schema_version for key, spec in TRIO_SUMMARY_TABLE_SPECS.items()
    }


def test_a_build_with_every_input_absent_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.errors import InputValidationError

    with pytest.raises(InputValidationError) as error:
        build_trio_summary_tables(default_trio_summary_inputs(tmp_path), tmp_path, command=["t"])
    assert error.value.code == "TRIO_SUMMARY_NO_INPUTS"
    assert main(["--tables-dir", str(tmp_path)]) == 2
    assert list(tmp_path.iterdir()) == []


def test_an_unreadable_input_fails_the_build_with_a_typed_error(tmp_path: Path) -> None:
    from snp_pipeline.errors import InputValidationError

    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    quality = tables_dir / "quality.tsv"
    quality.chmod(0)
    try:
        if os.access(quality, os.R_OK):
            pytest.skip("running with permissions that read any file")
        with pytest.raises(InputValidationError, match="quality.tsv"):
            build_trio_summary_tables(
                default_trio_summary_inputs(tables_dir), tables_dir, command=["t"]
            )
    finally:
        quality.chmod(0o644)


def test_the_accuracy_input_prefers_the_table_with_the_previous_binary(tmp_path: Path) -> None:
    assert default_trio_summary_inputs(tmp_path).accuracy == tmp_path / "accuracy.tsv"
    (tmp_path / "accuracy_with_baseline.tsv").write_text("", encoding="utf-8")

    assert (
        default_trio_summary_inputs(tmp_path).accuracy
        == tmp_path / "accuracy_with_baseline.tsv"
    )


def test_the_command_line_builds_into_the_output_directory(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    output = tmp_path / "out"

    assert main(["--tables-dir", str(tables_dir), "--output-dir", str(output)]) == 0

    for spec in TRIO_SUMMARY_TABLE_SPECS.values():
        assert (output / spec.filename).is_file()
    sidecar = json.loads(
        (output / f"{TRIO_SUMMARY_TABLE_SPECS['pareto'].filename}.metadata.json").read_text()
    )
    assert sidecar["command"][-2:] == ["--output-dir", str(output)]


def test_the_inputs_can_be_named_one_by_one(tmp_path: Path) -> None:
    tables_dir = _tables(tmp_path)
    _write_inputs(tables_dir)
    inputs = TrioSummaryInputs(
        accuracy=tables_dir / "accuracy.tsv",
        pareto_accuracy=_pareto_accuracy_path(tables_dir),
        quality=tables_dir / "quality.tsv",
        mendelian=tables_dir / "absent_mendelian.tsv",
        genotype_quality_summary=tables_dir / "genotype_quality_summary.tsv",
    )

    build_trio_summary_tables(inputs, tables_dir, command=["t"])

    state = load_trio_summary_tables(tables_dir, inputs=inputs).input_state("mendelian")
    assert state["present"] is False
    assert state["path"].endswith("absent_mendelian.tsv")
