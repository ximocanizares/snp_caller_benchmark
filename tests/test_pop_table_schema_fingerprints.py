"""Every row schema version a stage publishes must reach the fingerprint guarding it.

An IBS stage decides whether to rebuild by hashing its command, a stat-based
fingerprint of each input, and a ``parameters`` dict. The outputs enter that
hash as bare paths and never as bytes, so nothing about a table's *columns* is
in it unless the version that names those columns is put in ``parameters``.
Bumping a table's schema version therefore did not invalidate its cache: the
stage was skipped and the old columns survived under the new version's name.

Eleven assertions naming today's eleven tables would not have caught this
defect, because the defect is the *twelfth* table nobody wired in. So this
derives the set of published versions instead of listing it, from two
independent places, neither of which anyone has to remember to update:

1. **What the manifest says.** Each stage's manifest describes every table it
   publishes, and the version it attributes to a table is a claim about the
   bytes on disk. A version sitting inside a table's descriptor describes an
   artifact that a skipped run *reuses*, so it must be in that artifact's
   fingerprint. The manifest's own root ``schema_version`` is deliberately not
   collected: it describes the manifest, which is rewritten on every run
   including a skipped one, so no stale copy of it can survive. That is the
   principled line between the two kinds of version, and it is drawn by where
   the version sits rather than by an exclusion list.
2. **What the rows say.** Every one of these tables stamps its version into a
   ``schema_version`` column. A new table that got rows but no manifest entry
   is still caught.

The blind spot the two together leave is a new table that has neither rows in
these fixtures nor a manifest entry -- which is a table with no provenance
record, and a different defect from this one.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Iterator

import pytest

from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.pop_comparison_summary import build_pop_comparison_summary
from snp_pipeline.pop_reference_tables import build_pop_reference_tables
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.population_structure import build_population_structure

from test_pop_comparison_summary import (
    _write_freebayes_vcf,
    _write_population_config,
    _write_reference_vcf,
)


_VERSION_KEY_SUFFIX = "schema_version"


def unhashed_published_table_versions(
    manifest_path: Path,
    *,
    project_root: Path,
) -> list[str]:
    """Report every published table version missing from its own fingerprint.

    Returns a list of human-readable violations so a failure names the table
    and the version rather than only the count.
    """
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    violations: list[str] = []
    for label, descriptor in _table_descriptors(manifest):
        output = _resolve(project_root, descriptor["path"])
        sidecar = fingerprint_sidecar_path(output)
        if not sidecar.exists():
            # Not an output this stage fingerprints, so no reuse decision of
            # this stage can hand it back stale.
            continue
        hashed = _hashed_parameter_values(sidecar)
        for key, value in sorted(descriptor.items()):
            if key.endswith(_VERSION_KEY_SUFFIX) and isinstance(value, str):
                if value not in hashed:
                    violations.append(
                        f"{label}: manifest declares {key}={value}, "
                        f"absent from {sidecar.name}"
                    )
        for value in sorted(_row_schema_versions(output)):
            if value not in hashed:
                violations.append(
                    f"{label}: rows are stamped {value}, absent from {sidecar.name}"
                )
    return violations


def _table_descriptors(manifest: dict[str, Any]) -> Iterator[tuple[str, dict[str, Any]]]:
    """Yield every ``{name: {..., "path": ...}}`` entry the manifest publishes."""
    for group_name, group in sorted(manifest.items()):
        if not isinstance(group, dict):
            continue
        for table_name, descriptor in sorted(group.items()):
            if isinstance(descriptor, dict) and isinstance(descriptor.get("path"), str):
                yield f"{group_name}.{table_name}", descriptor


def _resolve(project_root: Path, path: str) -> Path:
    candidate = Path(path)
    return candidate if candidate.is_absolute() else project_root / candidate


def _hashed_parameter_values(sidecar: Path) -> set[str]:
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    parameters = payload["payload"]["parameters"]
    return {value for value in parameters.values() if isinstance(value, str)}


def _row_schema_versions(output: Path) -> set[str]:
    if not output.is_file():
        # Parquet outputs are directories; the manifest declares their source
        # version, which the first derivation already covers.
        return set()
    with output.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or _VERSION_KEY_SUFFIX not in reader.fieldnames:
            return set()
        return {row[_VERSION_KEY_SUFFIX] for row in reader if row[_VERSION_KEY_SUFFIX]}


def test_reference_tables_publish_no_table_version_their_fingerprints_ignore(
    tmp_path: Path,
) -> None:
    """The reference tables are in scope for the same reason the others are.

    Each of its two tables has its own fingerprint rather than sharing one, so
    this also pins that the check follows a declared table to *its* sidecar and
    not to whichever one the stage wrote last.
    """
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    assert (
        unhashed_published_table_versions(
            reference.manifest_path,
            project_root=tmp_path,
        )
        == []
    )


def test_caller_comparison_publishes_no_table_version_its_fingerprint_ignores(
    tmp_path: Path,
) -> None:
    comparison, _config = _build_comparison(tmp_path)

    assert (
        unhashed_published_table_versions(
            comparison.manifest_path,
            project_root=tmp_path,
        )
        == []
    )


def test_comparison_summary_publishes_no_table_version_its_fingerprint_ignores(
    tmp_path: Path,
) -> None:
    comparison, config = _build_comparison(tmp_path)
    summary = build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))

    assert (
        unhashed_published_table_versions(
            summary.manifest_path,
            project_root=tmp_path,
        )
        == []
    )


def test_population_structure_publishes_no_table_version_its_fingerprint_ignores(
    tmp_path: Path,
) -> None:
    comparison, config = _build_comparison(tmp_path)
    structure = build_population_structure(config, comparison_dirs=(comparison.output_dir,))

    assert (
        unhashed_published_table_versions(
            structure.manifest_path,
            project_root=tmp_path,
        )
        == []
    )


@pytest.mark.parametrize("declared_in_manifest", (True, False), ids=("manifest", "rows"))
def test_a_new_table_left_out_of_the_fingerprint_is_reported(
    tmp_path: Path,
    declared_in_manifest: bool,
) -> None:
    """The check must fail for a twelfth table, not merely pass on today's set.

    This is what an added table looks like on disk when its author wired up the
    writer, the sidecar and the provenance record but not the fingerprint's
    ``parameters``: a new output guarded by the stage's existing fingerprint,
    carrying a version that fingerprint has never heard of. Both derivations are
    exercised, because either one alone leaves a gap the other closes: a table
    whose manifest entry was forgotten is caught by its rows, and a table with no
    rows in a fixture is caught by its manifest entry.
    """
    comparison, _config = _build_comparison(tmp_path)
    decoy = comparison.output_dir / "decoy.tsv"
    header = "schema_version\tcaller\n"
    decoy.write_text(
        header + ("ibs-decoy-v1\tfreebayes\n" if not declared_in_manifest else ""),
        encoding="utf-8",
    )
    # The stage's own fingerprint, reused verbatim: exactly what writing the new
    # table's sidecar without touching the fingerprint builder produces.
    fingerprint_sidecar_path(decoy).write_text(
        fingerprint_sidecar_path(comparison.allele_concordance_table).read_text(
            encoding="utf-8"
        ),
        encoding="utf-8",
    )
    manifest = json.loads(comparison.manifest_path.read_text(encoding="utf-8"))
    descriptor: dict[str, Any] = {
        "format": "tsv",
        "path": decoy.relative_to(tmp_path).as_posix(),
        "row_count": 0 if declared_in_manifest else 1,
    }
    if declared_in_manifest:
        descriptor["schema_version"] = "ibs-decoy-v1"
    manifest["tables"]["decoy"] = descriptor
    comparison.manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    violations = unhashed_published_table_versions(
        comparison.manifest_path,
        project_root=tmp_path,
    )

    assert len(violations) == 1
    assert "tables.decoy" in violations[0]
    assert "ibs-decoy-v1" in violations[0]


def _build_comparison(tmp_path: Path):
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    freebayes_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_freebayes_vcf(freebayes_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    comparison = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=freebayes_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    return comparison, config
