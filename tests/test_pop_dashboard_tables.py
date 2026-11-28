"""The IBS dashboard's reading side: which published tables it will read.

Eight tables have no reader inside this package. Their only reader is
``marimo/population_dashboard.py``, which showed each one's ``schema_version``
in its provenance panel and compared it with nothing. These tests drive the
module the page now reads them through, so what the page will and will not
display is decided here rather than inside a notebook cell.
"""

from __future__ import annotations

import csv
import itertools
import math
from pathlib import Path
from typing import Mapping

import pytest

from snp_pipeline.pop_comparison_summary import (
    AF_SUMMARY_FIELDNAMES,
    ALLELE_SUMMARY_FIELDNAMES,
    GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
    GENOTYPE_SUMMARY_FIELDNAMES,
    POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
    POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
    POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
    POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    QUALITY_SUMMARY_FIELDNAMES,
    SAMPLE_SUMMARY_FIELDNAMES,
)
from snp_pipeline.pop_comparison import (
    ALLELE_FREQUENCY_FIELDNAMES,
    POP_ALLELE_FREQUENCY_SCHEMA_VERSION,
)
from snp_pipeline.population_structure import (
    DISTANCE_CORRELATION_FIELDNAMES,
    DISTANCE_FIELDNAMES,
    POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
    POP_DISTANCE_METRICS_SCHEMA_VERSION,
)
from snp_pipeline.reporting.pop_dashboard_tables import (
    COMPARISON_DETAIL,
    COMPARISON_TABLES,
    POP_DASHBOARD_DISTANCE_MAX_CALLERS,
    POP_DISTANCE_PLOTTED_METRIC,
    POP_DASHBOARD_REFUSAL_PREAMBLE,
    POP_DASHBOARD_TABLES,
    POP_QUAL_SWEEP_THRESHOLDS,
    PopDashboardEmptyReason,
    PopDistanceBound,
    load_pop_dashboard_table,
    load_pop_dashboard_tables,
    load_pop_distance_table,
    pop_dashboard_empty_reason,
    pop_dashboard_partial_reads,
    pop_dashboard_schema_problems,
    pop_qual_sweep_series,
    pop_qual_threshold_sweep,
    sample_pop_distance_pairs,
)


# The version the study's own population_structure/union/distance_metrics.tsv
# still carries. It is one column wider than v3 -- allele_sharing_distance was
# dropped on 2026-09-20 -- and it is the table these tests use whenever they
# need a version a reader refuses, because it is the one a reader meets.
RETIRED_DISTANCE_METRICS_SCHEMA_VERSION = "ibs-distance-metrics-v2"

# A version no table's reader lists, for the cases that only need *a* refusal
# rather than the one the study is living with.
UNREADABLE_SCHEMA_VERSION = "ibs-not-a-version-any-reader-accepts"

FIXTURE_CALLERS = ("deepvariant_glnexus", "freebayes")
FIXTURE_SAMPLES = ("NA20502", "NA20503")


def write_tsv(path: Path, fieldnames: tuple[str, ...], rows: list[dict[str, object]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return path


def _filled(fieldnames: tuple[str, ...], values: dict[str, object]) -> dict[str, object]:
    """One row carrying every column the writer declares.

    Built from the writer's own fieldname tuple rather than from a hand-typed
    header, so a column added to a table cannot leave this fixture describing a
    shape nothing writes any more.
    """
    return {name: values.get(name, "0") for name in fieldnames}


def distance_rows(
    schema_version: str,
    *,
    callers: tuple[str, ...] = FIXTURE_CALLERS,
    samples: tuple[str, ...] = FIXTURE_SAMPLES,
    plottable_pairs: Mapping[str, int] | None = None,
    disjoint_callers: tuple[str, ...] = (),
    truth_only_callers: tuple[str, ...] = (),
) -> list[dict[str, object]]:
    """The shape the writer produces: one grouped block per (caller, source).

    Grouped and not interleaved, which is the property the row cap this
    replaced fell over: a cut at a row index lands inside one caller's blocks
    and takes every later caller with it.

    ``plottable_pairs`` writes the other shape the writer produces, and the
    one that makes "present in every block" and "drawn by the figure" two
    different things. ``_pairwise_distances`` emits a row for every pair and
    leaves ``kosman_distance`` blank when ``compared_allele_count`` is zero,
    so a caller can fill both its blocks and still give the scatter almost
    nothing to plot. The value is how many of that caller's pairs carry a
    distance; the rest are written the way a zero-comparison pair is.

    ``disjoint_callers`` writes a caller whose two blocks both carry values,
    on different pairs. ``compared_allele_count`` is computed per source, so
    the pairs a caller compares nothing on are not the pairs the truth does,
    and a caller can have plenty of values on both sides and no pair with a
    value on both. It is in the notebook's own caller list and in no legend.

    ``truth_only_callers`` writes a caller name into the truth block and
    nowhere else, which is the other half of the same question: the figure
    joins a caller's own block against truth, so such a name is in the file
    and in no legend.
    """
    plottable_pairs = dict(plottable_pairs or {})
    rows = []
    for caller in callers:
        for index, source in enumerate(("truth", caller)):
            for pair_index, (sample_a, sample_b) in enumerate(
                itertools.combinations(samples, 2)
            ):
                blank = pair_index >= plottable_pairs.get(caller, len(samples) ** 2)
                if caller in disjoint_callers:
                    blank = pair_index % 2 == (0 if source == "truth" else 1)
                rows.append(
                    _filled(
                        DISTANCE_FIELDNAMES,
                        {
                            "schema_version": schema_version,
                            "caller": caller,
                            "source": source,
                            "allele_universe": "union",
                            "variant_scope": "SNP",
                            "sample_a": sample_a,
                            "sample_b": sample_b,
                            "compared_allele_count": "0" if blank else "120",
                            "kosman_distance": "" if blank else f"0.1{index}",
                            "genotype_discordance_distance": (
                                "" if blank else f"0.2{index}"
                            ),
                        },
                    )
                )
    for caller in truth_only_callers:
        for sample_a, sample_b in itertools.combinations(samples, 2):
            rows.append(
                _filled(
                    DISTANCE_FIELDNAMES,
                    {
                        "schema_version": schema_version,
                        "caller": caller,
                        "source": "truth",
                        "allele_universe": "union",
                        "variant_scope": "SNP",
                        "sample_a": sample_a,
                        "sample_b": sample_b,
                        "compared_allele_count": "120",
                        "kosman_distance": "0.10",
                        "genotype_discordance_distance": "0.20",
                    },
                )
            )
    return rows


def write_pop_dashboard_fixture(
    root: Path,
    *,
    distance_metrics_schema_version: str = POP_DISTANCE_METRICS_SCHEMA_VERSION,
    refuse: tuple[str, ...] = (),
    omit: tuple[str, ...] = (),
    callers: tuple[str, ...] = FIXTURE_CALLERS,
) -> Path:
    """A results root carrying the nine tables the dashboard reads.

    Only those nine: no caller manifests, no run_manifest.json, and of the
    detailed comparisons only ``allele_frequency.tsv``, which the AF scatter
    reads. The page renders without the rest, and a fixture that carried them
    would be testing the parts of the page that are not changing.

    ``refuse`` stamps a table with a version no reader accepts and ``omit``
    deletes it, both by the key the page knows the table by. Neither writes a
    table of its own: they rewrite what the eight blocks below produced, so a
    ninth table added to ``POP_DASHBOARD_TABLES`` is refusable and omittable
    the moment it is written here, without a second place to keep in step.

    ``callers`` names the callsets every table carries, by the key the
    pipeline writes into their ``caller`` column and their directory names.
    """
    tables = root / "tables"
    structure = root / "population_structure" / "union"
    write_tsv(
        tables / "allele_concordance_summary.tsv",
        ALLELE_SUMMARY_FIELDNAMES,
        [
            _filled(
                ALLELE_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "variant_type": variant_type,
                    "truth_af_bin": "common",
                    "allele_count": "100",
                    "shared_allele_count": "80",
                    "reference_only_allele_count": "20",
                    "query_only_allele_count": "10",
                    "reference_recall": "0.8",
                    "query_only_fraction": "0.1",
                },
            )
            for caller in callers
            for variant_type in ("SNP", "INDEL")
        ],
    )
    write_tsv(
        tables / "genotype_concordance_summary.tsv",
        GENOTYPE_SUMMARY_FIELDNAMES,
        [
            _filled(
                GENOTYPE_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "variant_type": variant_type,
                    "truth_af_bin": "ALL",
                    "genotype_row_count": "200",
                    "genotype_compared_count": "180",
                    "genotype_concordant_count": "170",
                    "genotype_discordant_count": "10",
                    "genotype_concordance": "0.944",
                },
            )
            for caller in callers
            for variant_type in ("SNP", "INDEL")
        ],
    )
    write_tsv(
        tables / "sample_concordance_summary.tsv",
        SAMPLE_SUMMARY_FIELDNAMES,
        [
            _filled(
                SAMPLE_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "sample_id": sample_id,
                    "variant_type": "ALL",
                    "truth_af_bin": "ALL",
                    "genotype_row_count": "90",
                    "genotype_compared_count": "88",
                    "genotype_concordant_count": "85",
                    "genotype_discordant_count": "3",
                    "genotype_concordance": "0.966",
                    "genotype_discordance_rate": "0.034",
                },
            )
            for caller in callers
            for sample_id in FIXTURE_SAMPLES
        ],
    )
    write_tsv(
        tables / "allele_frequency_summary.tsv",
        AF_SUMMARY_FIELDNAMES,
        [
            _filled(
                AF_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "variant_type": "SNP",
                    "truth_af_bin": "common",
                    "allele_count": "100",
                    "compared_af_count": "95",
                    "mae": "0.02",
                    "rmse": "0.03",
                    "pearson_af_correlation": "0.97",
                    "spearman_af_correlation": "0.96",
                },
            )
            for caller in callers
        ],
    )
    write_tsv(
        tables / "quality_filter_summary.tsv",
        QUALITY_SUMMARY_FIELDNAMES,
        [
            _filled(
                QUALITY_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "variant_type": "SNP",
                    "truth_af_bin": "ALL",
                    "allele_status": "shared",
                    "filter_category": "PASS",
                    "qual_bin": "100-200",
                    "allele_count": "50",
                    "qual_observed_count": "50",
                    "mean_qual": "150",
                    "min_qual": "100",
                    "max_qual": "200",
                },
            )
            for caller in callers
        ],
    )
    write_tsv(
        tables / "genotype_quality_summary.tsv",
        GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
        [
            _filled(
                GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
                {
                    "schema_version": POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
                    "caller": caller,
                    "variant_type": "SNP",
                    "truth_af_bin": "ALL",
                    "genotype_status": "compared",
                    "gq_bin": "40-50",
                    "dp_bin": "20-30",
                    "genotype_row_count": "70",
                    "genotype_compared_count": "70",
                    "genotype_concordant_count": "68",
                    "genotype_discordant_count": "2",
                    "genotype_concordance": "0.971",
                    "gq_observed_count": "70",
                    "gq_native_count": "70",
                    "dp_observed_count": "70",
                    "mean_gq": "45",
                    "mean_dp": "25",
                },
            )
            for caller in callers
        ],
    )
    write_tsv(
        structure / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(distance_metrics_schema_version, callers=callers),
    )
    write_tsv(
        structure / "distance_matrix_correlation.tsv",
        DISTANCE_CORRELATION_FIELDNAMES,
        [
            _filled(
                DISTANCE_CORRELATION_FIELDNAMES,
                {
                    "schema_version": POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
                    "caller": caller,
                    "allele_universe": "union",
                    "variant_scope": "SNP",
                    "distance_metric": "kosman_distance",
                    "compared_pair_count": "1",
                    "pearson_correlation": "0.91",
                    "spearman_correlation": "0.89",
                    "mae": "0.01",
                    "rmse": "0.02",
                },
            )
            for caller in callers
        ],
    )
    for caller in callers:
        write_tsv(
            root / "comparisons" / caller / "allele_frequency.tsv",
            ALLELE_FREQUENCY_FIELDNAMES,
            _af_detail_rows(POP_ALLELE_FREQUENCY_SCHEMA_VERSION, caller, 3),
        )
    for key in (*refuse, *omit):
        if key not in {spec.key for spec in POP_DASHBOARD_TABLES}:
            raise AssertionError(f"no dashboard table answers to {key!r}")
    for spec in POP_DASHBOARD_TABLES:
        # One table is a file per comparison rather than one file, so `refuse`
        # and `omit` act on every one of them: the reader's rule is that a
        # refusal empties the panel, not that it drops a caller.
        if spec.location == COMPARISON_DETAIL:
            paths = [
                root / "comparisons" / caller / spec.filename for caller in callers
            ]
        elif spec.location == COMPARISON_TABLES:
            paths = [tables / spec.filename]
        else:
            paths = [structure / spec.filename]
        for path in paths:
            if spec.key in omit:
                path.unlink()
            elif spec.key in refuse:
                _restamp(path, UNREADABLE_SCHEMA_VERSION)
    return root


def _restamp(path: Path, schema_version: str) -> None:
    """Rewrite every row's schema_version, leaving every other column alone."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    column = header.index("schema_version")
    rewritten = [lines[0]]
    for line in lines[1:]:
        fields = line.split("\t")
        fields[column] = schema_version
        rewritten.append("\t".join(fields))
    path.write_text("\n".join(rewritten) + "\n", encoding="utf-8")


def load_fixture(root: Path, **kwargs) -> dict:
    return load_pop_dashboard_tables(
        comparison_tables_root=root / "tables",
        summaries_root=root / "summaries",
        population_structure_dir=root / "population_structure" / "union",
        comparisons_root=root / "comparisons",
        **kwargs,
    )


def test_a_readable_table_is_handed_through_unchanged(tmp_path: Path) -> None:
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION),
    )

    read = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
    )

    assert read.problem is None
    assert read.schema_version == POP_DISTANCE_METRICS_SCHEMA_VERSION
    assert read.path == path
    assert [dict(row) for row in read.rows] == [
        {key: str(value) for key, value in row.items()}
        for row in distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION)
    ]


def test_an_unreadable_version_yields_no_rows_and_a_named_refusal(tmp_path: Path) -> None:
    """No numbers, and a refusal a reader can act on without reading the code."""
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(RETIRED_DISTANCE_METRICS_SCHEMA_VERSION),
    )

    read = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
    )

    assert read.rows == []
    assert read.problem is not None
    # The table, the version found, the version accepted and the file to
    # rebuild -- all four from the validator's own wording, not a second one.
    assert "distance_metrics" in read.problem
    assert RETIRED_DISTANCE_METRICS_SCHEMA_VERSION in read.problem
    assert POP_DISTANCE_METRICS_SCHEMA_VERSION in read.problem
    assert "distance_metrics.tsv" in read.problem
    # And the version it refused is still reported, so the provenance panel can
    # say what is on disk rather than leaving the column blank.
    assert read.schema_version == RETIRED_DISTANCE_METRICS_SCHEMA_VERSION


def test_listing_a_version_makes_a_refused_table_readable(tmp_path: Path) -> None:
    """The tuple is the mechanism; today's contents are not the test.

    Whether ibs-distance-metrics-v2 should be listed is a question about its
    columns. That adding it is what makes the page read the table is a question
    about the wiring, and it is this one.
    """
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(RETIRED_DISTANCE_METRICS_SCHEMA_VERSION),
    )
    refused = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
    )

    accepted = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(
            POP_DISTANCE_METRICS_SCHEMA_VERSION,
            RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        ),
    )

    assert refused.rows == []
    assert accepted.problem is None
    assert len(accepted.rows) == len(distance_rows(RETIRED_DISTANCE_METRICS_SCHEMA_VERSION))


def test_a_stale_version_below_the_first_row_is_refused_too(tmp_path: Path) -> None:
    """Every row is checked, not the first one the provenance panel printed.

    A directory copied in from an older run can leave two writers' rows in one
    file. Reading the version off row one is exactly how that goes unnoticed.
    """
    rows = distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION)
    rows[-1]["schema_version"] = RETIRED_DISTANCE_METRICS_SCHEMA_VERSION
    path = write_tsv(tmp_path / "distance_metrics.tsv", DISTANCE_FIELDNAMES, rows)

    read = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
    )

    assert read.rows == []
    assert read.problem is not None
    assert RETIRED_DISTANCE_METRICS_SCHEMA_VERSION in read.problem


def test_a_missing_or_empty_table_is_not_a_schema_problem(tmp_path: Path) -> None:
    """An absent table is a table to build, not a table to distrust.

    The page already says so, per panel, and has since before any of this. A
    version check that turned every empty results root into eight refusals
    would bury the one refusal that means something.
    """
    header_only = write_tsv(tmp_path / "empty.tsv", DISTANCE_FIELDNAMES, [])

    for path in (tmp_path / "absent.tsv", header_only):
        read = load_pop_dashboard_table(
            [path],
            table="distance_metrics",
            readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
        )
        assert read.rows == []
        assert read.problem is None
        assert read.schema_version == ""


def test_the_row_cap_the_page_loads_under_is_kept(tmp_path: Path) -> None:
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION),
    )

    read = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
        max_rows=2,
    )

    assert len(read.rows) == 2
    assert read.problem is None


def test_a_zero_row_cap_reads_nothing(tmp_path: Path) -> None:
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(RETIRED_DISTANCE_METRICS_SCHEMA_VERSION),
    )

    read = load_pop_dashboard_table(
        [path],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
        max_rows=0,
    )

    assert read.rows == []


def test_the_second_candidate_is_read_when_the_first_has_no_rows(tmp_path: Path) -> None:
    """`tables/` then `summaries/`, which is where these files used to live."""
    first = write_tsv(tmp_path / "tables" / "distance_metrics.tsv", DISTANCE_FIELDNAMES, [])
    second = write_tsv(
        tmp_path / "summaries" / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION),
    )

    read = load_pop_dashboard_table(
        [first, second],
        table="distance_metrics",
        readable=(POP_DISTANCE_METRICS_SCHEMA_VERSION,),
    )

    assert read.path == second
    assert len(read.rows) == 4


def test_every_dashboard_table_accepts_only_the_version_its_writer_stamps() -> None:
    """One entry each, because no older version has been shown to still read.

    Not a claim that only one ever can: the tuple exists so that an older
    version whose columns were compared can rejoin it. It is a claim that
    nobody has made that comparison yet, which is a different and smaller
    thing than silence.
    """
    current = {
        "comparison_summary": POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
        "genotype_summary": POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
        "sample_summary": POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
        "af_summary": POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
        "af_detail": POP_ALLELE_FREQUENCY_SCHEMA_VERSION,
        "quality_summary": POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
        "genotype_quality_summary": POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
        "distance": POP_DISTANCE_METRICS_SCHEMA_VERSION,
        "distance_correlation": POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
    }

    assert {spec.key for spec in POP_DASHBOARD_TABLES} == set(current)
    for spec in POP_DASHBOARD_TABLES:
        assert spec.readable == (current[spec.key],), spec.key


def test_one_stale_table_costs_only_itself(tmp_path: Path) -> None:
    """The seven good tables are read exactly as they were before."""
    intact = write_pop_dashboard_fixture(tmp_path / "intact")
    stale = write_pop_dashboard_fixture(
        tmp_path / "stale",
        distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
    )

    good = load_fixture(intact)
    bad = load_fixture(stale)

    assert [key for key, read in bad.items() if read.problem] == ["distance"]
    assert bad["distance"].rows == []
    for key in bad:
        if key == "distance":
            continue
        assert bad[key].rows == good[key].rows, key
        assert bad[key].problem is None, key


def test_the_whole_fixture_reads_clean_when_every_version_is_current(tmp_path: Path) -> None:
    reads = load_fixture(write_pop_dashboard_fixture(tmp_path / "root"))

    assert sorted(reads) == sorted(spec.key for spec in POP_DASHBOARD_TABLES)
    for key, read in reads.items():
        assert read.problem is None, key
        assert read.rows, key


def test_the_page_is_handed_the_refusals_in_the_order_it_reads_them(tmp_path: Path) -> None:
    """What the banner is built from: the refused tables, and only those."""
    root = write_pop_dashboard_fixture(
        tmp_path / "root",
        distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
    )
    reads = load_fixture(root)

    refused = pop_dashboard_schema_problems(reads.values())

    assert [read.key for read in refused] == ["distance"]
    assert pop_dashboard_schema_problems(
        load_fixture(write_pop_dashboard_fixture(tmp_path / "clean")).values()
    ) == []


# Appended by the figure empty-state work: what an empty panel is allowed to say.


def test_a_panel_over_a_table_that_was_never_built_keeps_its_own_words(tmp_path: Path) -> None:
    """An absent table is a table to build, and the panel has always said so.

    This is the half that must not change. A panel whose table is simply not
    there is not a defect being hidden; it is a stage that has not run.
    """
    reads = load_fixture(write_pop_dashboard_fixture(tmp_path / "root", omit=("distance",)))

    reason = pop_dashboard_empty_reason(reads, "No distance rows.", "distance")

    assert reason.refused is False
    assert reason.problems == ()
    assert reason.markdown == "No distance rows."
    assert reason.wrapped() == "No distance rows."


def test_a_panel_over_a_refused_table_says_so_in_the_validators_words(tmp_path: Path) -> None:
    """The refusal, not a second wording of it.

    Both renderings carry the validator's message verbatim: the one a callout
    shows beside a panel and the one a figure draws inside its own axes. A
    figure leaves this page as an SVG, so the reason has to survive the
    download, which is why there is a plain-text form at all.
    """
    reads = load_fixture(
        write_pop_dashboard_fixture(
            tmp_path / "root",
            distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        )
    )

    reason = pop_dashboard_empty_reason(reads, "No distance rows.", "distance")

    assert reason.refused is True
    assert reason.problems == (reads["distance"].problem,)
    for rendered in (reason.markdown, reason.wrapped(width=400)):
        assert reads["distance"].problem in rendered
        assert "No distance rows." not in rendered


def test_a_panel_naming_no_table_can_only_say_the_ordinary_thing(tmp_path: Path) -> None:
    """Runtime rows, output sizes and stage status are not checked tables.

    Their panels pass no keys and keep saying what they say now, which is
    still true for them. Naming none has to mean "never a refusal", or every
    unchecked panel would start claiming one the moment any table went stale.
    """
    reads = load_fixture(
        write_pop_dashboard_fixture(
            tmp_path / "root",
            distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        )
    )

    reason = pop_dashboard_empty_reason(reads, "No runtime rows.")

    assert reason.refused is False
    assert reason.wrapped() == "No runtime rows."


def test_a_panel_fed_by_two_tables_reports_only_the_refused_one(tmp_path: Path) -> None:
    reads = load_fixture(
        write_pop_dashboard_fixture(
            tmp_path / "root",
            distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        )
    )

    reason = pop_dashboard_empty_reason(
        reads, "No matrix rows.", "distance_correlation", "distance"
    )

    assert reason.problems == (reads["distance"].problem,)


def test_a_key_no_table_answers_to_is_not_a_refusal(tmp_path: Path) -> None:
    """A page that raises here would be a page that does not render.

    A marimo cell that raises takes its downstream cells with it, so a key
    that has gone stale must not blank the page. What stops a stale key
    silently disabling a panel's refusal note is a source test over the
    notebook, which derives the keys each panel is fed by rather than
    trusting the ones it passes.
    """
    reads = load_fixture(write_pop_dashboard_fixture(tmp_path / "root"))

    reason = pop_dashboard_empty_reason(reads, "No rows.", "no_such_table")

    assert reason.refused is False
    assert reason.wrapped() == "No rows."


def test_the_wrapped_reason_fits_the_axes_it_is_drawn_in(tmp_path: Path) -> None:
    """Drawn inside a figure, the validator's message has to be broken up.

    matplotlib does not wrap text, so an unwrapped refusal renders as one line
    running off both edges of the axes -- present in the file, unreadable on
    the page and in the downloaded SVG.
    """
    reads = load_fixture(
        write_pop_dashboard_fixture(
            tmp_path / "root",
            distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        )
    )

    reason = pop_dashboard_empty_reason(reads, "No distance rows.", "distance")
    wrapped = reason.wrapped(width=64)

    assert len(wrapped.splitlines()) > 1
    # Within the width, or a single word that could not be broken to fit --
    # which is the bound `wrapped` offers and the only one it can, since it
    # declines to break long words. Asserting a flat `<= width` would be
    # asserting the opposite of what the function documents; it happens to
    # hold for every message a validator writes today, and that is luck about
    # the data rather than a property of the code.
    for line in wrapped.splitlines():
        assert len(line) <= 64 or len(line.split()) == 1, line
    # The words survive the wrapping, up to the line breaks it inserts.
    assert " ".join(wrapped.split()) == " ".join(
        f"{POP_DASHBOARD_REFUSAL_PREAMBLE} {reads['distance'].problem}".split()
    )
    # And the two tokens a reader has to act on survive it whole. Both are
    # hyphenated, and a version broken across a line is one nobody can grep
    # for -- which is what textwrap does to them by default.
    assert RETIRED_DISTANCE_METRICS_SCHEMA_VERSION in wrapped
    assert POP_DISTANCE_METRICS_SCHEMA_VERSION in wrapped


def test_every_refused_table_a_panel_can_name_reaches_it(tmp_path: Path) -> None:
    """Driven from the registry: a ninth table is covered without being listed."""
    for spec in POP_DASHBOARD_TABLES:
        root = write_pop_dashboard_fixture(tmp_path / spec.key, refuse=(spec.key,))
        reads = load_fixture(root)

        reason = pop_dashboard_empty_reason(reads, "No rows.", spec.key)

        assert reason.refused is True, spec.key
        assert spec.table in reason.wrapped(width=200), spec.key


def test_the_wrapped_reason_overflows_rather_than_breaking_an_unbreakable_word() -> None:
    """The bound the wrapping declines to offer, stated as a test.

    A path or a version longer than the axes are wide goes on a line of its
    own and runs over the edge. That is the deliberate half of the trade in
    ``wrapped``: a reader can select an overlong identifier, and cannot
    reassemble one that has been broken across two lines.
    """
    token = "ibs-" + "x" * 120 + "-v9"
    reason = PopDashboardEmptyReason(missing_message="", problems=(f"Refused: {token}",))

    lines = reason.wrapped(width=40).splitlines()

    assert token in lines
    assert max(len(line) for line in lines) > 40
    assert all(len(line) <= 40 or len(line.split()) == 1 for line in lines)


# ---------------------------------------------------------------------------
# The distance table's bound: callers refused, sample pairs sampled.
#
# `distance_metrics.tsv` used to be read under a cap on the row index, and a
# read that hit the cap stopped with a bare `break` -- nothing recorded and
# nothing shown. The file is written one grouped block per (caller, source),
# so that cap did not thin the table: it kept the first callers whole and
# dropped the last ones, and because the scatter builds its caller list from
# the non-truth blocks, a caller whose own block fell past the cap was not
# drawn at all. The page showed fewer callers than the run had and said
# nothing.
#
# What is asserted below is that property rather than any particular number:
# a table holding more callers than the bound cannot produce rows a figure
# would draw as if they were the whole run.
# ---------------------------------------------------------------------------

DISTANCE_TABLE = "distance_metrics"
DISTANCE_READABLE = (POP_DISTANCE_METRICS_SCHEMA_VERSION,)


def write_distance_table(path: Path, **kwargs) -> Path:
    return write_tsv(
        path,
        DISTANCE_FIELDNAMES,
        distance_rows(POP_DISTANCE_METRICS_SCHEMA_VERSION, **kwargs),
    )


def named_callers(count: int) -> tuple[str, ...]:
    return tuple(f"caller_{index:02d}" for index in range(count))


def named_samples(count: int) -> tuple[str, ...]:
    return tuple(f"NA{20500 + index}" for index in range(count))


def read_distance(path: Path, **bound_kwargs) -> object:
    return load_pop_distance_table(
        path,
        table=DISTANCE_TABLE,
        readable=DISTANCE_READABLE,
        bound=PopDistanceBound(**bound_kwargs),
    )


def scatter_callers(rows: list[dict[str, str]]) -> set[str]:
    """The caller list ``fig_distance_scatter`` builds from these rows.

    Copied from the notebook deliberately: what a reader sees is this set, not
    the set of callers in the file, and a caller whose own block is missing
    disappears from the figure without emptying it. Asserting on row counts
    would miss exactly that.
    """
    return {row["caller"] for row in rows if row["source"] != "truth"}


def plotted_callers(rows: list[dict[str, str]]) -> set[str]:
    """The callers that end up in the figure's legend.

    Narrower than ``scatter_callers`` and the one a reader actually sees.
    matplotlib puts a caller in the legend when something was drawn for it,
    and the figure draws nothing for a caller with no pair carrying a value on
    both sides of the join -- so a caller can be in every block, in the
    notebook's own caller list, and still be invisible.
    """
    return {caller for caller in scatter_callers(rows) if joined_pairs(rows, caller)}


def joined_pairs(rows: list[dict[str, str]], caller: str) -> set[tuple[str, str]]:
    """The pairs the figure actually plots for one caller.

    It joins the truth row and the caller row per sample pair and skips a pair
    unless both are present *and* both carry a value: the writer emits a row
    for every pair and blanks the distance when no alleles were compared, so
    presence is not enough. This is the notebook's own condition.
    """
    sides = {}
    for source in ("truth", caller):
        sides[source] = {
            (row["sample_a"], row["sample_b"])
            for row in rows
            if row["caller"] == caller
            and row["source"] == source
            and row[POP_DISTANCE_PLOTTED_METRIC] != ""
        }
    return sides["truth"] & sides[caller]


def test_a_table_within_the_bound_is_read_whole_and_says_nothing(tmp_path: Path) -> None:
    """The regression check: today's study is far under every bound.

    Five callers and twenty samples is 1,900 rows. Nothing may be sampled,
    nothing refused, and no banner raised -- a page that started announcing a
    partial read of a table it read whole would be its own kind of dishonest.
    """
    callers = named_callers(5)
    samples = named_samples(20)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=samples
    )

    read = read_distance(path)

    assert read.problem is None
    assert read.truncation is None
    assert len(read.rows) == 5 * 2 * 190
    assert scatter_callers(read.rows) == set(callers)
    assert pop_dashboard_partial_reads([read]) == []


def test_a_table_holding_more_callers_than_the_bound_is_refused(tmp_path: Path) -> None:
    """More callers than the page draws is an error, not a quiet trim.

    The bound is taken from the reader rather than typed here, so this test is
    about the rule and survives the number changing.
    """
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 2)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=named_samples(3)
    )

    read = read_distance(path)

    assert read.rows == []
    assert read.problem is not None
    # Both numbers, because "too many callers" without them is not actionable.
    assert str(len(callers)) in read.problem
    assert str(POP_DASHBOARD_DISTANCE_MAX_CALLERS) in read.problem
    assert "distance_metrics" in read.problem


def test_an_oversized_table_cannot_render_a_figure_that_looks_complete(
    tmp_path: Path,
) -> None:
    """The property the row cap broke, stated as the figure sees it.

    Under the row cap this table would have handed the page ten whole callers
    and a partial eleventh, and the scatter would have drawn ten of twelve
    with nothing anywhere saying so.

    The claim, stated to the path it covers: no bound this reader applies can
    leave a figure drawing fewer callers than the table plots -- not the
    caller bound here, and not the pair sample, which
    ``test_the_drawn_caller_set_never_depends_on_the_bound`` covers. It is not
    a claim that every caller *named* in the file reaches the legend. A caller
    whose pairs compared no alleles draws nothing however the file is read,
    and ``test_a_caller_the_whole_table_cannot_plot_is_not_the_bounds_doing``
    pins that as a property of the data rather than something the bound owes
    an account of.
    """
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 2)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=named_samples(4)
    )

    read = read_distance(path)

    assert scatter_callers(read.rows) == set()
    assert set(callers) - scatter_callers(read.rows) == set(callers)


def test_the_caller_bound_is_about_callers_and_not_about_rows(tmp_path: Path) -> None:
    """A tiny file with many callers is refused; a big one with few is not.

    Row count and caller count are independent, and the old cap could only see
    the first. Both tables here are the wrong side of the other's bound.
    """
    many_callers = write_distance_table(
        tmp_path / "many_callers.tsv",
        callers=named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 1),
        samples=named_samples(2),
    )
    many_rows = write_distance_table(
        tmp_path / "many_rows.tsv",
        callers=named_callers(2),
        samples=named_samples(40),
    )

    small_file = read_distance(many_callers)
    large_file = read_distance(many_rows)

    assert len(small_file.rows) == 0
    assert small_file.problem is not None
    assert len(large_file.rows) == 2 * 2 * 780
    assert large_file.problem is None
    assert large_file.truncation is None


def test_a_bound_raised_to_the_caller_count_admits_the_table(tmp_path: Path) -> None:
    """The refusal names a way out, and it has to be a real one."""
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 2)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=named_samples(3)
    )

    read = read_distance(path, max_callers=len(callers))

    assert read.problem is None
    assert scatter_callers(read.rows) == set(callers)


def test_a_sampled_read_says_how_many_pairs_it_drew(tmp_path: Path) -> None:
    """A partial read declares itself, with both counts and the seed."""
    samples = named_samples(10)  # 45 pairs
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=named_callers(2), samples=samples
    )

    read = read_distance(path, max_pairs=12, seed=7)

    assert read.truncation is not None
    assert "12" in read.truncation
    assert "45" in read.truncation
    assert "seed 7" in read.truncation
    assert pop_dashboard_partial_reads([read]) == [read]


def test_a_sampled_read_is_not_a_refusal(tmp_path: Path) -> None:
    """The two are opposite cases and the page tells them apart by these.

    A refusal means the panel is empty; a sample means it is full of real
    numbers about fewer rows. Collapsing them into one field would make the
    page say "this panel is empty because the table was refused" under a
    panel of points.
    """
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(8),
    )

    read = read_distance(path, max_pairs=5)

    assert read.problem is None
    assert read.rows
    assert pop_dashboard_schema_problems([read]) == []
    assert pop_dashboard_partial_reads([read]) == [read]


def test_a_refused_table_is_not_reported_as_a_partial_read(tmp_path: Path) -> None:
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 1),
        samples=named_samples(3),
    )

    read = read_distance(path)

    assert pop_dashboard_schema_problems([read]) == [read]
    assert pop_dashboard_partial_reads([read]) == []


def test_a_pair_sample_keeps_the_same_pairs_on_both_sides_of_the_join(
    tmp_path: Path,
) -> None:
    """The one way a seeded sample could still be wrong.

    The figure joins the truth row and the caller row per sample pair and
    skips a pair unless both are there. Sampling the two sides independently
    would not halve the points -- keeping half of each side leaves a quarter
    of the pairs -- and the loss would be invisible, because the panel would
    still say how many pairs were kept.
    """
    callers = named_callers(4)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=named_samples(12)
    )

    read = read_distance(path, max_pairs=9, seed=3)

    for caller in callers:
        assert len(joined_pairs(read.rows, caller)) == 9
    # ...and it is one pair set, not four that happen to be the same size.
    assert len({frozenset(joined_pairs(read.rows, caller)) for caller in callers}) == 1


def test_a_pair_sample_loses_no_row_of_a_kept_pair(tmp_path: Path) -> None:
    """Every block is thinned to exactly the kept pairs, and none further."""
    callers = named_callers(3)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv", callers=callers, samples=named_samples(9)
    )

    read = read_distance(path, max_pairs=6, seed=11)

    blocks = {}
    for row in read.rows:
        blocks.setdefault((row["caller"], row["source"]), set()).add(
            (row["sample_a"], row["sample_b"])
        )
    assert len(blocks) == len(callers) * 2
    assert {frozenset(pairs) for pairs in blocks.values()} == {
        frozenset(joined_pairs(read.rows, callers[0]))
    }


def test_the_same_seed_draws_the_same_pairs_and_another_seed_does_not(
    tmp_path: Path,
) -> None:
    """Reproducible between renders, which is why the seed is fixed."""
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(14),
    )

    first = read_distance(path, max_pairs=10, seed=5)
    again = read_distance(path, max_pairs=10, seed=5)
    other = read_distance(path, max_pairs=10, seed=6)

    assert joined_pairs(first.rows, "caller_00") == joined_pairs(again.rows, "caller_00")
    assert joined_pairs(first.rows, "caller_00") != joined_pairs(other.rows, "caller_00")


def test_the_pair_sample_does_not_depend_on_the_order_of_the_file() -> None:
    """Seeded on the pairs themselves, so a reordered file draws the same ones.

    Two runs whose writers emitted the blocks in a different order are still
    the same experiment, and a sample that moved with the order would make
    them look like different ones.
    """
    pairs = [(f"NA{index}", f"NA{index + 1}") for index in range(30)]

    forward = sample_pop_distance_pairs(pairs, max_pairs=8, seed=2)
    backward = sample_pop_distance_pairs(list(reversed(pairs)), max_pairs=8, seed=2)

    assert forward == backward
    assert len(forward) == 8


@pytest.mark.parametrize("max_pairs", [0, -1])
def test_a_pair_bound_of_zero_or_less_draws_every_pair(max_pairs: int) -> None:
    """No bound rather than an empty figure, which is what 0 would read as."""
    pairs = [(f"NA{index}", f"NA{index + 1}") for index in range(5)]

    assert len(sample_pop_distance_pairs(pairs, max_pairs=max_pairs, seed=0)) == 5


def test_a_bounded_read_still_refuses_an_unreadable_version(tmp_path: Path) -> None:
    """The bound is added to the version check, not put in front of it."""
    path = write_tsv(
        tmp_path / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(
            RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
            callers=named_callers(2),
            samples=named_samples(6),
        ),
    )

    read = read_distance(path, max_pairs=2)

    assert read.rows == []
    assert read.truncation is None
    assert "Unreadable IBS distance_metrics schema version" in read.problem
    assert read.schema_version == RETIRED_DISTANCE_METRICS_SCHEMA_VERSION


def test_an_absent_distance_table_is_neither_refused_nor_partial(tmp_path: Path) -> None:
    read = read_distance(tmp_path / "absent.tsv")

    assert read.rows == []
    assert read.problem is None
    assert read.truncation is None


def test_the_loader_applies_the_bound_to_the_distance_table_and_nothing_else(
    tmp_path: Path,
) -> None:
    """Sampling belongs to this table because of what its one figure does.

    Every other table on the page is one someone reads row counts off, so a
    quietly sampled one would be a wrong number rather than a thinner cloud.
    This pins that the bound reaches exactly one key.
    """
    root = write_pop_dashboard_fixture(tmp_path / "ibs")
    write_distance_table(
        root / "population_structure" / "union" / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(7),
    )

    reads = load_fixture(root, distance_bound=PopDistanceBound(max_pairs=4))

    assert reads["distance"].truncation is not None
    assert [read.key for read in pop_dashboard_partial_reads(reads.values())] == [
        "distance"
    ]


def test_the_loader_reads_the_distance_table_whole_without_a_bound(
    tmp_path: Path,
) -> None:
    """A caller that passes no bound gets the file, not a silent default cut."""
    root = write_pop_dashboard_fixture(tmp_path / "ibs")
    write_distance_table(
        root / "population_structure" / "union" / "distance_metrics.tsv",
        callers=named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 3),
        samples=named_samples(3),
    )

    reads = load_fixture(root)

    assert reads["distance"].problem is None
    assert len(reads["distance"].rows) == (POP_DASHBOARD_DISTANCE_MAX_CALLERS + 3) * 2 * 3


# ---------------------------------------------------------------------------
# The other door to the same failure: the sample, rather than the row cap,
# taking a caller out of the figure.
#
# A pair contributes a point only when the truth row and the caller's own row
# both carry a distance, and `_pairwise_distances` writes a row for every pair
# with the distance blank whenever no alleles were compared. So a caller can
# be in every block, and in the notebook's own caller list, and still have a
# handful of plottable pairs -- which a uniform sample of pairs can miss
# entirely. The sentence "N of M sample pairs drawn" would still be true, and
# the reader would still be looking at a legend short of a caller.
#
# What these pin is the invariant, not the arithmetic: the set of callers the
# figure draws may not depend on the bound.
# ---------------------------------------------------------------------------


def whole_and_sampled(path: Path, **bound_kwargs):
    """The same file read without a pair bound and with one."""
    return (
        read_distance(path, max_pairs=0),
        read_distance(path, **bound_kwargs),
    )


def test_a_pair_sample_may_not_cost_the_figure_a_caller(tmp_path: Path) -> None:
    """The shape that gets here: one caller with almost nothing to plot.

    Twenty samples is 190 pairs. ``caller_01`` fills both its blocks but
    carries a distance on two of them, which is what a caller comparing no
    alleles on the rest looks like on disk. A uniform sample of twenty pairs
    misses both, and the figure loses the caller.
    """
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(20),
        plottable_pairs={"caller_01": 2},
    )

    whole, sampled = whole_and_sampled(path, max_pairs=20, seed=0)

    assert plotted_callers(whole.rows) == {"caller_00", "caller_01"}
    assert len(joined_pairs(whole.rows, "caller_01")) == 2
    assert sampled.rows == []
    assert sampled.truncation is None
    assert sampled.problem is not None
    assert "caller_01" in sampled.problem
    assert "caller_00" not in sampled.problem


def test_the_refusal_names_every_caller_the_sample_would_drop(tmp_path: Path) -> None:
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(3),
        samples=named_samples(20),
        plottable_pairs={"caller_01": 1, "caller_02": 2},
    )

    read = read_distance(path, max_pairs=10, seed=0)

    assert read.problem is not None
    assert "caller_01" in read.problem
    assert "caller_02" in read.problem
    # And the remedy has to be one a reader can act on.
    assert "IBS_DASHBOARD_DISTANCE_MAX_PAIRS=190" in read.problem


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4, 5, 6, 7])
def test_the_drawn_caller_set_never_depends_on_the_bound(
    seed: int, tmp_path: Path
) -> None:
    """The invariant, over seeds, whichever way each one falls.

    A seeded sample is reproducible, which is not the same as safe: what has
    to hold for every seed is that the page either draws the callers the whole
    table draws, or draws nothing and says why. A seed that happened to keep
    one of ``caller_01``'s two pairs is as acceptable as one that did not; a
    seed that quietly drops it is not.
    """
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(3),
        samples=named_samples(20),
        plottable_pairs={"caller_01": 2, "caller_02": 40},
    )

    whole, sampled = whole_and_sampled(path, max_pairs=20, seed=seed)

    if sampled.problem is not None:
        assert sampled.rows == []
    else:
        assert plotted_callers(sampled.rows) == plotted_callers(whole.rows)


def test_a_sample_that_keeps_every_caller_is_allowed(tmp_path: Path) -> None:
    """The bound still bites where it is meant to."""
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(3),
        samples=named_samples(20),
    )

    whole, sampled = whole_and_sampled(path, max_pairs=30, seed=0)

    assert sampled.problem is None
    assert sampled.truncation is not None
    assert plotted_callers(sampled.rows) == plotted_callers(whole.rows)
    for caller in plotted_callers(sampled.rows):
        assert len(joined_pairs(sampled.rows, caller)) == 30


def test_the_declaration_counts_callers_and_not_only_pairs(tmp_path: Path) -> None:
    """A sentence that counts only pairs is what let a caller vanish under it."""
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(3),
        samples=named_samples(20),
    )

    read = read_distance(path, max_pairs=30, seed=0)

    assert "3 caller" in read.truncation
    assert "30 of 190 sample pairs" in read.truncation


def test_a_caller_the_whole_table_cannot_plot_is_not_the_bounds_doing(
    tmp_path: Path,
) -> None:
    """The residual, pinned so it is a decision rather than an oversight.

    A caller whose every pair compared no alleles draws nothing whether the
    page reads the file whole or samples it. The bound did not take it, so the
    bound says nothing about it -- reporting it here would be reporting a
    property of the data through a channel that exists to account for what the
    page itself dropped. It stays visible in the audit panel's row counts and
    invisible in the legend, exactly as on an unbounded read.
    """
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(20),
        plottable_pairs={"caller_01": 0},
    )

    whole, sampled = whole_and_sampled(path, max_pairs=20, seed=0)

    assert plotted_callers(whole.rows) == {"caller_00"}
    assert sampled.problem is None
    assert plotted_callers(sampled.rows) == {"caller_00"}


def test_the_caller_bound_counts_the_callers_the_figure_draws(tmp_path: Path) -> None:
    """Names in the file are not callers on the page.

    The bound used to count distinct ``caller`` values over every row, which
    is neither what the figure draws nor what the refusal claims. A truth
    block carries a caller name too, so a run whose truth rows mention a
    caller with no output of its own used up the bound for a caller nobody
    could see.
    """
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS),
        samples=named_samples(3),
        truth_only_callers=("caller_98", "caller_99"),
    )

    read = read_distance(path)

    assert read.problem is None
    assert len(plotted_callers(read.rows)) == POP_DASHBOARD_DISTANCE_MAX_CALLERS


def test_a_caller_that_plots_nothing_does_not_use_up_the_caller_bound(
    tmp_path: Path,
) -> None:
    """The same question from the other side: blanks are not callers either."""
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 2)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=callers,
        samples=named_samples(3),
        plottable_pairs={callers[-1]: 0, callers[-2]: 0},
    )

    read = read_distance(path)

    assert read.problem is None
    assert len(plotted_callers(read.rows)) == POP_DASHBOARD_DISTANCE_MAX_CALLERS


def test_the_caller_bound_still_refuses_that_many_drawable_callers(
    tmp_path: Path,
) -> None:
    """Narrowing the count must not narrow the bound away."""
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 1)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=callers,
        samples=named_samples(3),
        truth_only_callers=("caller_98",),
    )

    read = read_distance(path)

    assert read.rows == []
    assert f"holds {len(callers)} callers" in read.problem


def test_a_caller_with_no_pair_on_both_sides_does_not_use_up_the_bound(
    tmp_path: Path,
) -> None:
    """Values on both sides is not the same as a value on both sides of a pair.

    ``compared_allele_count`` is computed per source, so the pairs a caller
    compares nothing on are not the pairs the truth does. Such a caller has a
    full truth block, a full block of its own, and no pair the scatter can put
    a point on. Counting it as a caller refuses a page over something no
    reader could have seen, and would let it be "lost" by a sample that never
    had it.
    """
    callers = named_callers(POP_DASHBOARD_DISTANCE_MAX_CALLERS + 1)
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=callers,
        samples=named_samples(6),
        disjoint_callers=(callers[-1],),
    )

    read = read_distance(path)

    assert read.problem is None
    assert callers[-1] in scatter_callers(read.rows)
    assert callers[-1] not in plotted_callers(read.rows)
    assert len(plotted_callers(read.rows)) == POP_DASHBOARD_DISTANCE_MAX_CALLERS


def test_a_caller_with_no_pair_on_both_sides_cannot_be_lost_by_a_sample(
    tmp_path: Path,
) -> None:
    """It draws nothing either way, so the bound owes no account of it."""
    path = write_distance_table(
        tmp_path / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(20),
        disjoint_callers=("caller_01",),
    )

    whole, sampled = whole_and_sampled(path, max_pairs=20, seed=0)

    assert plotted_callers(whole.rows) == {"caller_00"}
    assert sampled.problem is None
    assert plotted_callers(sampled.rows) == {"caller_00"}


# ---------------------------------------------------------------------------
# The impossible-genotype quarantine, which the page declares whatever it says.
# ---------------------------------------------------------------------------


def _write_quarantine_table(path: Path, rows: list[dict[str, str]]) -> Path:
    from snp_pipeline.pop_reference_tables import (
        PLOIDY_QUARANTINE_FIELDNAMES,
        PLOIDY_QUARANTINE_RULE,
        POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
    )

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=PLOIDY_QUARANTINE_FIELDNAMES, delimiter="\t"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    **{name: "" for name in PLOIDY_QUARANTINE_FIELDNAMES},
                    "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
                    "rule": PLOIDY_QUARANTINE_RULE,
                    **row,
                }
            )
    return path


def test_the_quarantine_note_names_what_was_removed(tmp_path: Path) -> None:
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    _write_quarantine_table(
        tmp_path / "comparisons" / "freebayes" / "ploidy_quarantine.tsv",
        [
            {
                "callset": "freebayes",
                "chrom": "chr11",
                "pos": "123865154",
                "allele_row_count": "5",
                "violating_sample_count": "7",
            }
        ],
    )
    _write_quarantine_table(tmp_path / "truth" / "tables" / "truth_reference_ploidy_quarantine.tsv", [])

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.coordinate_count == 1
    assert report.kind == "danger"
    assert "chr11:123865154" in report.markdown
    assert "7 flagged sample genotypes" in report.markdown
    # The callset that removed nothing is named too, so a reader can tell a
    # callset that was checked from one whose table is not there.
    assert "**truth_reference**: checked, no coordinate removed." in report.markdown


def test_the_quarantine_note_is_written_when_nothing_was_removed(tmp_path: Path) -> None:
    """Zero is a sentence, not an absence of one."""
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    _write_quarantine_table(
        tmp_path / "comparisons" / "gatk_genomicsdb_by_chrom" / "ploidy_quarantine.tsv",
        [],
    )

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.coordinate_count == 0
    assert report.kind == "neutral"
    assert "Coordinates removed as impossible or ambiguous genotypes" in report.markdown
    assert "**gatk_genomicsdb_by_chrom**: checked, no coordinate removed." in report.markdown


def test_no_quarantine_table_at_all_does_not_read_as_zero(tmp_path: Path) -> None:
    """A results root built before the guard existed must not look clean.

    This is the case a conditional banner would render as silence, and silence
    is indistinguishable from a page whose tables were checked and found
    perfect.
    """
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.reads == ()
    assert report.kind == "warn"
    assert "cannot say whether" in report.markdown
    assert "That is not the same as none" in report.markdown


def test_a_quarantine_table_at_an_unreadable_version_is_not_read_as_zero(
    tmp_path: Path,
) -> None:
    """A refused table costs the page that callset's count, and says so."""
    from snp_pipeline.pop_reference_tables import POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    path = _write_quarantine_table(
        tmp_path / "comparisons" / "freebayes" / "ploidy_quarantine.tsv",
        [{"callset": "freebayes", "chrom": "chr1", "pos": "10"}],
    )
    path.write_text(
        path.read_text(encoding="utf-8").replace(
            POP_PLOIDY_QUARANTINE_SCHEMA_VERSION, "ibs-ploidy-quarantine-v0-unreadable"
        ),
        encoding="utf-8",
    )

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.coordinate_count == 0
    assert report.kind == "warn"
    assert "ibs-ploidy-quarantine-v0-unreadable" in report.markdown


def test_a_quarantine_row_with_an_unknown_rule_is_not_read_as_a_removal(
    tmp_path: Path,
) -> None:
    """A rule this checkout does not write is refused, as the reused-run reader refuses it."""
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    _write_quarantine_table(
        tmp_path / "comparisons" / "freebayes" / "ploidy_quarantine.tsv",
        [{"callset": "freebayes", "chrom": "chr1", "pos": "10", "rule": "some_other_rule"}],
    )

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.coordinate_count == 0
    assert report.kind == "warn"
    assert [read.problem is not None for read in report.reads] == [True]
    assert "some_other_rule" in report.markdown


def test_the_quarantine_note_names_both_rules(tmp_path: Path) -> None:
    """A coordinate removed as ambiguous is not called impossible by the page."""
    from snp_pipeline.pop_reference_tables import (
        CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE,
        PLOIDY_QUARANTINE_RULE,
    )
    from snp_pipeline.reporting.pop_dashboard_tables import load_pop_ploidy_quarantine

    _write_quarantine_table(
        tmp_path / "comparisons" / "join_per_sample" / "ploidy_quarantine.tsv",
        [
            {
                "callset": "join_per_sample",
                "chrom": "chr1",
                "pos": "907",
                "rule": CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE,
                "allele_row_count": "6",
                "violating_sample_count": "1",
            }
        ],
    )

    report = load_pop_ploidy_quarantine(
        comparison_root=tmp_path / "comparisons",
        truth_tables_dir=tmp_path / "truth" / "tables",
    )

    assert report.kind == "danger"
    assert "chr1:907" in report.markdown
    assert f"`{CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE}`" in report.markdown
    assert f"`{PLOIDY_QUARANTINE_RULE}`" in report.markdown


# ---------------------------------------------------------------------------
# The ninth table: one file per comparison, read through the same reader.
# ---------------------------------------------------------------------------


def _af_detail_rows(schema_version: str, caller: str, count: int) -> list[dict[str, object]]:
    return [
        _filled(
            ALLELE_FREQUENCY_FIELDNAMES,
            {
                "schema_version": schema_version,
                "caller": caller,
                "allele_id": f"chr1:{index + 1}:A:G",
                "chrom": "chr1",
                "pos": str(index + 1),
                "ref": "A",
                "alt": "G",
                "variant_type": "SNP",
                "allele_status": "shared",
                "truth_af": "0.25",
                "caller_af": "0.26",
                "signed_af_error": "0.01",
                "absolute_af_error": "0.01",
                "truth_af_bin": "common",
            },
        )
        for index in range(count)
    ]


def test_the_af_detail_table_is_read_through_the_checked_reader(tmp_path: Path) -> None:
    """The AF scatter's own file, under the validation the other eight get.

    It is the one table the page drew from a bare reader, so its schema version
    was printed in the provenance panel and compared with nothing -- which is
    the state every other table was in before ``c19e0c0``.
    """
    reads = load_fixture(write_pop_dashboard_fixture(tmp_path / "root"))

    read = reads["af_detail"]
    assert read.problem is None
    assert read.schema_version == POP_ALLELE_FREQUENCY_SCHEMA_VERSION
    # Every comparison directory's rows, in directory order.
    assert [row["caller"] for row in read.rows] == [
        caller for caller in FIXTURE_CALLERS for _ in range(3)
    ]


def test_one_stale_comparison_refuses_the_whole_af_scatter(tmp_path: Path) -> None:
    """A version no reader accepts costs the panel its rows and says so.

    All of them, not that caller's. ``problem`` means "this read produced no
    rows", and every panel that renders it -- the banner, the empty-figure note
    -- says the panel under it is empty. A read that dropped one caller and
    kept the rest would be a scatter silently missing a caller while the page
    claimed a refusal, which is the shape ``load_pop_distance_table`` already
    refuses for the same reason.
    """
    root = write_pop_dashboard_fixture(tmp_path / "root")
    _restamp(
        root / "comparisons" / FIXTURE_CALLERS[0] / "allele_frequency.tsv",
        UNREADABLE_SCHEMA_VERSION,
    )

    reads = load_fixture(root)

    read = reads["af_detail"]
    assert read.rows == []
    assert read.problem is not None
    assert "allele_frequency" in read.problem
    assert UNREADABLE_SCHEMA_VERSION in read.problem
    assert read.schema_version == UNREADABLE_SCHEMA_VERSION
    # And it reaches the banner and the panels through the one channel.
    assert [read.key for read in pop_dashboard_schema_problems(reads.values())] == [
        "af_detail"
    ]
    reason = pop_dashboard_empty_reason(reads, "No allele_frequency.tsv rows", "af_detail")
    assert reason.refused is True
    # The other eight are untouched.
    assert [key for key, value in reads.items() if value.problem] == ["af_detail"]


def test_a_missing_comparisons_tree_is_absent_rather_than_refused(tmp_path: Path) -> None:
    """No file is a table to build, and the panel has always said so."""
    root = write_pop_dashboard_fixture(tmp_path / "root")
    for caller in FIXTURE_CALLERS:
        (root / "comparisons" / caller / "allele_frequency.tsv").unlink()

    read = load_fixture(root)["af_detail"]

    assert read.rows == []
    assert read.problem is None


def test_the_af_detail_row_cap_declares_itself_when_it_bites(tmp_path: Path) -> None:
    """The cap is per file, and the panel says whether it fired.

    Measured on the study's own published comparisons, the cap fires today:
    freebayes writes 2,060 rows and the default is 2,000. The file is ordered
    by genomic position, so what the cap keeps is the lowest coordinates --
    and the figure's own caption declared the policy rather than whether it
    had bitten, which reads as a whole-genome scatter of the first chromosome.
    """
    root = write_pop_dashboard_fixture(tmp_path / "root")

    reads = load_fixture(root, max_rows={"af_detail": 2})

    read = reads["af_detail"]
    assert read.problem is None
    assert len(read.rows) == 2 * len(FIXTURE_CALLERS)
    assert read.truncation is not None
    assert "allele_frequency" in read.truncation
    assert "IBS_DASHBOARD_AF_SCATTER_MAX_ROWS" in read.truncation
    assert [value.key for value in pop_dashboard_partial_reads(reads.values())] == [
        "af_detail"
    ]


def test_a_cap_the_files_do_not_reach_says_nothing(tmp_path: Path) -> None:
    """The precision half: a declaration that always appears declares nothing."""
    reads = load_fixture(
        write_pop_dashboard_fixture(tmp_path / "root"), max_rows={"af_detail": 1000}
    )

    assert reads["af_detail"].truncation is None
    assert pop_dashboard_partial_reads(reads.values()) == []


# ---------------------------------------------------------------------------
# The QUAL threshold sweep, which is computed here rather than in a cell.
# ---------------------------------------------------------------------------

# The version written before the builder emitted the allele_status x qual_bin
# rollup the sweep reads.
PRE_ROLLUP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION = "ibs-quality-filter-summary-v1"


def _rollup_summary_root(tmp_path: Path) -> Path:
    """The builder's own quality table over a fixture with known counts.

    Built by ``build_pop_comparison_summary`` rather than written by hand, so
    what the sweep is tested against is what the stage publishes -- the
    defect was a row the sweep assumed and the builder never wrote, which a
    hand-written fixture carrying that row would have hidden.
    """
    from test_pop_comparison_summary import _build_rollup_summary  # noqa: PLC0415

    return _build_rollup_summary(tmp_path).output_dir


def _load_summary_tables(tables: Path) -> dict:
    return load_pop_dashboard_tables(
        comparison_tables_root=tables,
        summaries_root=tables / "absent_summaries",
        population_structure_dir=tables / "absent_structure",
    )


def _sweep_row(sweep, caller: str, variant_type: str, threshold: str) -> dict:
    return next(
        row
        for row in sweep.rows
        if row["caller_key"] == caller
        and row["variant_type"] == variant_type
        and row["threshold"] == threshold
    )


def _drop_rows(path: Path, predicate) -> None:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = tuple(reader.fieldnames or ())
        kept = [row for row in reader if not predicate(row)]
    write_tsv(path, fieldnames, kept)


def _is_status_rollup(row: dict[str, str]) -> bool:
    """The rows the builder did not write before the fix."""
    return (
        row["truth_af_bin"] == "ALL"
        and row["filter_category"] == "ALL"
        and row["allele_status"] != "ALL"
        and row["qual_bin"] != "ALL"
    )


def test_the_qual_sweep_counts_the_alleles_the_builder_published(tmp_path: Path) -> None:
    """Non-zero where the table has alleles, and equal to the table's own totals.

    The sweep used to sum rows that did not exist and draw a reference recall
    of zero for every caller at every threshold. At the ``any`` threshold it
    must count every call of each status, so its counts are checked against
    ``allele_concordance_summary.tsv``, the other table that counts them.
    """
    reads = _load_summary_tables(_rollup_summary_root(tmp_path))
    assert reads["quality_summary"].problem is None

    sweep = pop_qual_threshold_sweep(reads["quality_summary"].rows)

    assert sweep.problem is None
    allele_totals = next(
        row
        for row in reads["comparison_summary"].rows
        if row["caller"] == "freebayes"
        and row["variant_type"] == "SNP"
        and row["truth_af_bin"] == "ALL"
    )
    shared = int(allele_totals["shared_allele_count"])
    query_only = int(allele_totals["query_only_allele_count"])
    reference_only = int(allele_totals["reference_only_allele_count"])
    assert (shared, query_only, reference_only) == (3, 2, 1)
    everything = _sweep_row(sweep, "freebayes", "SNP", "any")
    assert everything["shared_calls"] == shared
    assert everything["query_only_calls"] == query_only
    assert everything["called_alleles"] == everything["retained_calls"] == shared + query_only
    assert everything["reference_alleles"] == shared + reference_only
    assert everything["retained_fraction"] == 1.0
    assert everything["reference_recall"] == pytest.approx(3 / 4)
    assert everything["query_only_fraction"] == pytest.approx(2 / 5)

    # Every call in this fixture has a QUAL, so the thresholds that only drop
    # calls without one -- or below 10 -- drop nothing. The reference-only
    # allele is not a call: it has no QUAL because the caller emitted nothing
    # for it, and it is neither kept by ``any`` nor dropped by ``>=0``.
    swept = ("retained_calls", "retained_fraction", "reference_recall", "query_only_fraction")
    for threshold in (">=0", ">=1", ">=10"):
        row = _sweep_row(sweep, "freebayes", "SNP", threshold)
        assert {key: row[key] for key in swept} == {key: everything[key] for key in swept}
    at_twenty = _sweep_row(sweep, "freebayes", "SNP", ">=20")
    assert (at_twenty["shared_calls"], at_twenty["query_only_calls"]) == (3, 0)
    assert at_twenty["retained_fraction"] == pytest.approx(3 / 5)
    assert at_twenty["reference_recall"] == pytest.approx(3 / 4)
    assert at_twenty["query_only_fraction"] == 0.0
    # A threshold that keeps nothing keeps nothing, and a fraction of nothing
    # is not zero: it has no value.
    at_hundred = _sweep_row(sweep, "freebayes", "SNP", ">=100")
    assert at_hundred["retained_calls"] == 0
    assert at_hundred["retained_fraction"] == 0.0
    assert at_hundred["reference_recall"] == 0.0
    assert at_hundred["query_only_fraction"] is None


def _quality_rows(
    caller: str,
    variant_type: str,
    counts: Mapping[str, Mapping[str, int]],
    *,
    totals: bool = True,
) -> list[dict[str, object]]:
    """Status x QUAL-bin rollup rows, and each status's total unless told not to."""
    rows = []
    for status, bins in counts.items():
        scoped = {
            "schema_version": POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
            "caller": caller,
            "variant_type": variant_type,
            "truth_af_bin": "ALL",
            "allele_status": status,
            "filter_category": "ALL",
        }
        for qual_bin, count in bins.items():
            rows.append(
                _filled(
                    QUALITY_SUMMARY_FIELDNAMES,
                    {**scoped, "qual_bin": qual_bin, "allele_count": str(count)},
                )
            )
        if totals:
            rows.append(
                _filled(
                    QUALITY_SUMMARY_FIELDNAMES,
                    {**scoped, "qual_bin": "ALL", "allele_count": str(sum(bins.values()))},
                )
            )
    return rows


# A count in every QUAL bin, so every threshold keeps a different number of
# calls and moving any threshold by one bin changes what it keeps. SNP calls
# all carry a QUAL; INDEL has calls without one, so ``any`` and ``>=0`` differ.
SWEEP_FIXTURE = {
    "SNP": {
        "shared": {
            "0": 1, "1-9": 2, "10-19": 4, "20-29": 8, "30-49": 16, "50-99": 32, "100+": 64,
        },
        "query_only": {
            "0": 64, "1-9": 32, "10-19": 16, "20-29": 8, "30-49": 4, "50-99": 2, "100+": 1,
        },
        "reference_only": {"missing": 73},
    },
    "INDEL": {
        "shared": {"missing": 1, "30-49": 2},
        "query_only": {"missing": 4, "0": 8},
        "reference_only": {"missing": 16},
    },
}
# (shared calls, query-only calls) kept at each threshold, written out rather
# than derived, so a test of the sweep's slicing does not reuse it.
SWEEP_FIXTURE_KEPT = {
    "SNP": {
        "any": (127, 127),
        ">=0": (127, 127),
        ">=1": (126, 63),
        ">=10": (124, 31),
        ">=20": (120, 15),
        ">=30": (112, 7),
        ">=50": (96, 3),
        ">=100": (64, 1),
    },
    "INDEL": {
        "any": (3, 12),
        ">=0": (2, 8),
        ">=1": (2, 0),
        ">=10": (2, 0),
        ">=20": (2, 0),
        ">=30": (2, 0),
        ">=50": (0, 0),
        ">=100": (0, 0),
    },
}


def test_every_qual_threshold_keeps_exactly_the_calls_at_or_above_it() -> None:
    """Each threshold pinned, over calls in every bin.

    Reference-only alleles sit in the ``missing`` bin, because a caller that
    emitted nothing gave them no QUAL. They are kept out of what a threshold
    retains -- counting them made ``any`` retain more than ``>=0`` over calls
    that all had a QUAL -- and stay in recall's denominator, where a threshold
    that drops a shared call turns it into a missed reference allele.
    """
    rows = [
        row
        for variant_type, counts in SWEEP_FIXTURE.items()
        for row in _quality_rows("freebayes", variant_type, counts)
    ]

    sweep = pop_qual_threshold_sweep(rows)

    assert sweep.problem is None
    assert [row["threshold"] for row in sweep.rows if row["variant_type"] == "SNP"] == list(
        SWEEP_FIXTURE_KEPT["SNP"]
    )
    for variant_type, kept in SWEEP_FIXTURE_KEPT.items():
        counts = SWEEP_FIXTURE[variant_type]
        called = sum(counts["shared"].values()) + sum(counts["query_only"].values())
        reference = sum(counts["shared"].values()) + sum(counts["reference_only"].values())
        for threshold, (shared, query_only) in kept.items():
            row = _sweep_row(sweep, "freebayes", variant_type, threshold)
            retained = shared + query_only
            context = (variant_type, threshold)
            assert (row["shared_calls"], row["query_only_calls"]) == (shared, query_only), context
            assert row["retained_calls"] == retained, context
            assert row["called_alleles"] == called, context
            assert row["reference_alleles"] == reference, context
            assert row["retained_fraction"] == pytest.approx(retained / called), context
            assert row["reference_recall"] == pytest.approx(shared / reference), context
            assert row["query_only_fraction"] == (
                pytest.approx(query_only / retained) if retained else None
            ), context
    snp_any = _sweep_row(sweep, "freebayes", "SNP", "any")
    snp_zero = _sweep_row(sweep, "freebayes", "SNP", ">=0")
    assert snp_any["retained_calls"] == snp_zero["retained_calls"] == 254
    assert snp_any["retained_fraction"] == snp_zero["retained_fraction"] == 1.0


def test_a_sweep_ratio_with_nothing_under_it_has_no_value() -> None:
    """None, not zero, for a denominator of zero -- per ratio.

    A caller whose alleles here are all query-only has no reference allele to
    recall; one whose alleles are all reference-only made no call to retain.
    A recall of 0.0 for the first would be drawn as a caller that missed
    everything, which is not what happened. The second one's recall is a real
    zero: there were reference alleles, and it called none of them.
    """
    rows = [
        *_quality_rows("only_query", "SNP", {"query_only": {"20-29": 5}}),
        *_quality_rows("only_reference", "SNP", {"reference_only": {"missing": 7}}),
    ]

    sweep = pop_qual_threshold_sweep(rows)

    assert sweep.problem is None
    for threshold, _ in POP_QUAL_SWEEP_THRESHOLDS:
        no_reference = _sweep_row(sweep, "only_query", "SNP", threshold)
        assert no_reference["reference_recall"] is None, threshold
        assert no_reference["retained_fraction"] is not None, threshold
        no_calls = _sweep_row(sweep, "only_reference", "SNP", threshold)
        assert no_calls["retained_fraction"] is None, threshold
        assert no_calls["query_only_fraction"] is None, threshold
        assert no_calls["reference_recall"] == 0.0, threshold
    assert _sweep_row(sweep, "only_query", "SNP", ">=20")["retained_fraction"] == 1.0
    assert _sweep_row(sweep, "only_query", "SNP", ">=30")["retained_fraction"] == 0.0


def test_the_plotted_series_is_a_gap_where_a_ratio_has_no_value() -> None:
    """What the figure draws: one value per threshold, NaN rather than 0.0."""
    rows = [
        *_quality_rows("only_query", "SNP", {"query_only": {"20-29": 5}}),
        *_quality_rows("freebayes", "SNP", SWEEP_FIXTURE["SNP"]),
    ]
    sweep = pop_qual_threshold_sweep(rows)

    gaps = pop_qual_sweep_series(
        sweep.rows, caller="only_query", variant_type="SNP", column="reference_recall"
    )
    recall = pop_qual_sweep_series(
        sweep.rows, caller="freebayes", variant_type="SNP", column="reference_recall"
    )

    assert len(gaps) == len(recall) == len(POP_QUAL_SWEEP_THRESHOLDS)
    assert all(math.isnan(value) for value in gaps)
    assert recall == pytest.approx(
        [shared / 200 for shared, _ in SWEEP_FIXTURE_KEPT["SNP"].values()]
    )
    # A caller or variant type the sweep has no row for draws no value either.
    absent = pop_qual_sweep_series(
        sweep.rows, caller="freebayes", variant_type="INDEL", column="reference_recall"
    )
    assert all(math.isnan(value) for value in absent)


def test_a_status_with_qual_bins_and_no_total_is_a_problem() -> None:
    """Bins without the total they must add up to are not bins over zero."""
    rows = [
        *_quality_rows("freebayes", "SNP", {"shared": {"50-99": 3}, "query_only": {"0": 2}}),
        *_quality_rows("freebayes", "SNP", {"reference_only": {"missing": 1}}, totals=False),
    ]

    sweep = pop_qual_threshold_sweep(rows)

    assert sweep.rows == ()
    assert sweep.problem is not None
    assert "freebayes SNP reference_only" in sweep.problem
    assert "no total" in sweep.problem
    assert "freebayes SNP shared" not in sweep.problem


def test_a_qual_bin_the_sweep_does_not_know_is_named_rather_than_left_out() -> None:
    """A bin outside QUAL_BINS is a reader that cannot place it.

    Its count is in the status total, so summing every bin would add up and
    the sweep would drop those calls from every threshold without saying so.
    Rebuilding the table cannot fix it -- the writer and this reader disagree
    on the bins -- so the sentence says what does rather than sending a reader
    to rebuild.
    """
    rows = _quality_rows(
        "freebayes", "SNP", {"shared": {"50-99": 3, "1000+": 2}, "query_only": {"0": 1}}
    )

    sweep = pop_qual_threshold_sweep(rows)

    assert sweep.rows == ()
    assert sweep.problem is not None
    assert "'1000+'" in sweep.problem
    assert "freebayes SNP shared" in sweep.problem
    assert "QUAL_BINS" in sweep.problem
    assert "rebuild" not in sweep.problem.lower()
    assert "build_pop_comparison_summary" not in sweep.problem


def test_a_qual_table_without_the_status_rollup_is_a_problem_not_a_zero_curve(
    tmp_path: Path,
) -> None:
    """The table the builder wrote before the fix, stamped with today's version.

    Its status totals are there and its status x QUAL-bin rollup is not, which
    is exactly the shape that drew zeros. The version check cannot catch it --
    this file claims a version whose writer emits the rollup -- so the sweep
    checks the rows it sums against the totals they must add up to, and says
    which are missing rather than drawing them as zero.
    """
    tables = _rollup_summary_root(tmp_path)
    _drop_rows(tables / "quality_filter_summary.tsv", _is_status_rollup)
    reads = _load_summary_tables(tables)
    assert reads["quality_summary"].problem is None

    sweep = pop_qual_threshold_sweep(reads["quality_summary"].rows)

    assert sweep.rows == ()
    assert sweep.problem is not None
    assert "quality_filter_summary" in sweep.problem
    for status in ("shared", "query_only", "reference_only"):
        assert f"freebayes SNP {status}" in sweep.problem
    assert "build_pop_comparison_summary" in sweep.problem


def test_a_qual_rollup_that_does_not_add_up_to_its_total_is_a_problem(
    tmp_path: Path,
) -> None:
    """Part of a rollup is not a smaller sweep, it is a wrong one."""
    tables = _rollup_summary_root(tmp_path)
    _drop_rows(
        tables / "quality_filter_summary.tsv",
        lambda row: _is_status_rollup(row)
        and row["allele_status"] == "query_only"
        and row["qual_bin"] == "10-19",
    )

    sweep = pop_qual_threshold_sweep(_load_summary_tables(tables)["quality_summary"].rows)

    assert sweep.rows == ()
    assert sweep.problem is not None
    assert "freebayes SNP query_only" in sweep.problem
    assert "freebayes SNP shared" not in sweep.problem


def test_a_quality_table_written_before_the_rollup_is_refused(tmp_path: Path) -> None:
    """v1 tables lack the rollup, so a reader that accepted v1 would draw zeros.

    Refused by version rather than by the sweep's own check, because the
    version is what a skipped rebuild hands back untouched: the summary stage
    reuses its outputs when its fingerprint matches, and the fingerprint hashes
    this version. Without the bump a rebuild on unchanged comparisons would
    keep the table that drew zeros.
    """
    assert PRE_ROLLUP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION != (
        POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION
    )
    tables = _rollup_summary_root(tmp_path)
    _drop_rows(tables / "quality_filter_summary.tsv", _is_status_rollup)
    _restamp(
        tables / "quality_filter_summary.tsv",
        PRE_ROLLUP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
    )

    reads = _load_summary_tables(tables)

    read = reads["quality_summary"]
    assert read.rows == []
    assert read.problem is not None
    assert PRE_ROLLUP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION in read.problem
    assert pop_qual_threshold_sweep(read.rows).rows == ()
    assert pop_dashboard_empty_reason(reads, "No QUAL threshold rows", "quality_summary").refused


def test_a_qual_count_that_is_not_a_count_is_a_problem_not_a_zero() -> None:
    """A blank count is not zero alleles, and the page is not the place to raise."""
    row = _filled(
        QUALITY_SUMMARY_FIELDNAMES,
        {
            "schema_version": POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
            "caller": "freebayes",
            "variant_type": "SNP",
            "truth_af_bin": "ALL",
            "allele_status": "shared",
            "filter_category": "ALL",
            "qual_bin": "ALL",
            "allele_count": "",
        },
    )

    sweep = pop_qual_threshold_sweep([row])

    assert sweep.rows == ()
    assert sweep.problem is not None
    assert "freebayes SNP shared" in sweep.problem
    assert "is not a count" in sweep.problem
