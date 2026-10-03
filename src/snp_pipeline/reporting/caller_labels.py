"""How a caller is named on screen, kept apart from how it is named on disk.

The caller this project was built around is now called ``pop_var_caller``.
Everything that *identifies* it still says ``join_per_sample``: run
directories, the ``caller`` column of every canonical table, manifests,
fingerprints, CLI flags and configuration keys. Those are what archived results
are found and joined by, so they do not change. What changes is the label a
reader sees, and this module is the one place it comes from -- for the
dashboards, and for the figures and label-only columns ``reporting`` draws.

Nothing here reads or writes a file. A dashboard maps at display time: a table
keeps its keys, and only what is drawn or shown reads as a label.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping

POP_VAR_CALLER_LABEL = "pop_var_caller"

# The caller's identifier, and the prefix its configured variants share
# (``join_per_sample_no_dust_no_baq``, ``join_per_sample_high_fidelity``...).
POP_VAR_CALLER_KEY = "join_per_sample"
_POP_VAR_CALLER_VARIANT_PREFIX = f"{POP_VAR_CALLER_KEY}_"

# A series replayed from an archived bundle of the caller before a rewrite.
# Same suffix as ``caller_version_comparison.BASELINE_CALLER_SUFFIX``.
PREVIOUS_VERSION_SUFFIX = "_previous"

CALLER_LABELS = {
    # GIAB trio callers.
    "freebayes": "FreeBayes",
    "gatk": "GATK",
    "deepvariant": "DeepVariant",
    POP_VAR_CALLER_KEY: POP_VAR_CALLER_LABEL,
    "join_per_sample_no_dust": f"{POP_VAR_CALLER_LABEL} (no DUST)",
    "join_per_sample_no_dust_no_baq": f"{POP_VAR_CALLER_LABEL} (no DUST, no BAQ)",
    "join_per_sample_previous": f"{POP_VAR_CALLER_LABEL} (previous)",
    # HipSTR is an STR genotyper drawn only on the SSR dashboard.
    "hipstr": "HipSTR",
    # 1000 Genomes IBS cohort callsets (``population.CANONICAL_POP_CALLERS``).
    "deepvariant_glnexus": "DeepVariant + GLnexus",
    "gatk_combinegvcfs_by_chrom": "GATK CombineGVCFs by chrom",
    "gatk_combinegvcfs_single_bed": "GATK CombineGVCFs single BED",
    "gatk_genomicsdb_by_chrom": "GATK GenomicsDB by chrom",
    "gatk_genomicsdb_single_bed": "GATK GenomicsDB single BED",
    "join_per_sample_high_fidelity": f"{POP_VAR_CALLER_LABEL} high",
    "join_per_sample_low_fidelity": f"{POP_VAR_CALLER_LABEL} low",
}

# Columns whose value is a caller key and which a page shows as the caller:
# a table renders them through ``caller_label`` and downloads them as stored.
# The SSR tables call a caller a ``tool``. ``source`` and ``callset`` also hold
# values that are not callers ("truth", "manifest"), which ``caller_label``
# passes through unchanged.
CALLER_NAME_COLUMNS = ("caller", "caller_engine", "tool", "callset", "source")

# Columns a page shows *because* they hold the identifier -- the canonical key
# beside its label, the directory a run sits in, a run id or caller-overlap id
# built from keys. They keep ``join_per_sample`` on screen, as file paths do:
# relabelling them would show a name that no directory, flag or table on disk
# carries, under a header that promises the identifier.
CALLER_IDENTIFIER_COLUMNS = frozenset(
    {
        "caller_key",
        "canonical_label",
        "caller_dir",
        "intersection_id",
        "run_id",
    }
)


def caller_label(caller: object) -> object:
    """The on-screen name of ``caller``; anything that is not a caller key, unchanged.

    A ``join_per_sample_<variant>`` key the mapping does not list still reads
    as ``pop_var_caller (<variant>)`` rather than as its key, and a
    ``<caller>_previous`` series as ``<label> (previous)``. Non-strings, empty
    strings and values that are already labels pass through, so a column can
    be mapped without first checking what it holds.
    """
    if not isinstance(caller, str) or not caller:
        return caller
    if caller in CALLER_LABELS:
        return CALLER_LABELS[caller]
    if caller.endswith(PREVIOUS_VERSION_SUFFIX):
        base = caller.removesuffix(PREVIOUS_VERSION_SUFFIX)
        base_label = caller_label(base)
        if base_label != base:
            return f"{base_label} (previous)"
    if caller.startswith(_POP_VAR_CALLER_VARIANT_PREFIX):
        variant = caller.removeprefix(_POP_VAR_CALLER_VARIANT_PREFIX).replace("_", " ")
        return f"{POP_VAR_CALLER_LABEL} ({variant})"
    return caller


def is_caller_key(value: object) -> bool:
    """Whether ``value`` is a caller key that reads differently as a label."""
    return isinstance(value, str) and caller_label(value) != value


def display_rows(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """Copies of ``rows`` laid out for display; the rows themselves are not touched.

    Two things change, both of which a table's format mapping cannot do:

    * a column *named* after a caller -- the caller-overlap table has one
      boolean column per caller -- is headed by the caller's label;
    * a ``caller_label`` column is recomputed from ``caller``, so a table
      written before the rename does not show the old label beside the new.

    The ``caller`` column itself keeps its key here. A page shows it through
    ``dashboard_views.caller_table``, which labels it on screen while the
    table's own download keeps the key.
    """
    shown = []
    for row in rows:
        copy = {
            (caller_label(column) if is_caller_key(column) else column): value
            for column, value in row.items()
        }
        caller = row.get("caller")
        if "caller_label" in copy and is_caller_key(caller):
            copy["caller_label"] = caller_label(caller)
        shown.append(copy)
    return shown
