"""The IBS dashboard's reading side: which published tables it will read.

Eight tables have no reader inside this package. Their only reader is
``marimo/population_dashboard.py``, which showed each one's ``schema_version``
in its provenance panel and compared it with nothing. These tests drive the
module the page now reads them through, so what the page will and will not
display is decided here rather than inside a notebook cell.
"""

from __future__ import annotations

import csv
from pathlib import Path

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
from snp_pipeline.population_structure import (
    DISTANCE_CORRELATION_FIELDNAMES,
    DISTANCE_FIELDNAMES,
    POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
    POP_DISTANCE_METRICS_SCHEMA_VERSION,
)
from snp_pipeline.reporting.pop_dashboard_tables import (
    POP_DASHBOARD_REFUSAL_PREAMBLE,
    POP_DASHBOARD_TABLES,
    PopDashboardEmptyReason,
    load_pop_dashboard_table,
    load_pop_dashboard_tables,
    pop_dashboard_empty_reason,
    pop_dashboard_schema_problems,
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


def distance_rows(schema_version: str) -> list[dict[str, object]]:
    rows = []
    for caller in FIXTURE_CALLERS:
        for index, source in enumerate(("truth", caller)):
            rows.append(
                _filled(
                    DISTANCE_FIELDNAMES,
                    {
                        "schema_version": schema_version,
                        "caller": caller,
                        "source": source,
                        "allele_universe": "union",
                        "variant_scope": "SNP",
                        "sample_a": FIXTURE_SAMPLES[0],
                        "sample_b": FIXTURE_SAMPLES[1],
                        "compared_allele_count": "120",
                        "kosman_distance": f"0.1{index}",
                        "genotype_discordance_distance": f"0.2{index}",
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
) -> Path:
    """A results root carrying the eight tables the dashboard reads.

    Only those eight: no caller manifests, no detailed comparisons, no
    run_manifest.json. The page renders without them, and a fixture that
    carried them would be testing the parts of the page that are not changing.

    ``refuse`` stamps a table with a version no reader accepts and ``omit``
    deletes it, both by the key the page knows the table by. Neither writes a
    table of its own: they rewrite what the eight blocks below produced, so a
    ninth table added to ``POP_DASHBOARD_TABLES`` is refusable and omittable
    the moment it is written here, without a second place to keep in step.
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
            for caller in FIXTURE_CALLERS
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
            for caller in FIXTURE_CALLERS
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
            for caller in FIXTURE_CALLERS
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
            for caller in FIXTURE_CALLERS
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
            for caller in FIXTURE_CALLERS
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
            for caller in FIXTURE_CALLERS
        ],
    )
    write_tsv(
        structure / "distance_metrics.tsv",
        DISTANCE_FIELDNAMES,
        distance_rows(distance_metrics_schema_version),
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
            for caller in FIXTURE_CALLERS
        ],
    )
    for key in (*refuse, *omit):
        if key not in {spec.key for spec in POP_DASHBOARD_TABLES}:
            raise AssertionError(f"no dashboard table answers to {key!r}")
    for spec in POP_DASHBOARD_TABLES:
        path = (
            tables / spec.filename
            if spec.location == "comparison_tables"
            else structure / spec.filename
        )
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
