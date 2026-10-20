"""The tandem-repeat catalog pvc reads: where it is, how it is built, what it was.

pvc segments every genome it walks, fits and calls against a catalog of the
reference's tandem repeats, built once by ``pvc repeat-catalog``. Each of its
subcommands looks for ``<reference>.repeats.parquet`` beside the FASTA unless
told otherwise, and refuses psps walked under another catalog. The toolkit
always passes ``--catalog`` explicitly, so the file a run used is the one it
records.

Where it is. A reference's ``repeat_catalog`` in the machine configuration;
when none is declared, ``<fasta>.repeats.parquet`` beside the FASTA, as pvc
itself defaults. A study's sources are read-only, so a study declares one under
its data root.

How it is built. ``python -m snp_pipeline.repeat_catalog --reference
<name>``, from the study root on the host, runs ``pvc repeat-catalog`` in the
development container and writes, beside the catalog:

* ``<catalog>.build.json``, the build record: the catalog's sha256 and size,
  the reference it describes, the command, the pvc binary that built it
  (sha256, version, the checkout's commit and dirtiness) and the log pvc wrote
  beside the catalog, ``<catalog>.log`` (its path and sha256). A rebuild is never
  silent: an existing catalog with a matching record, for the same reference
  FASTA, is reused, and one without is refused unless ``--force`` (which also
  replaces a record that cannot be read).
* the reference view, when the catalog is not beside the FASTA:
  ``<catalog without .repeats.parquet>`` and its ``.fai``, symbolic links to the
  FASTA and its index. ``pvc dev type-regions`` takes no ``--catalog``; it reads the
  catalog beside the reference it is given, so it is given the view.

A study's sources are read-only: a catalog (and its view) is never built under
the machine configuration's ``roots.source``.

Adopting. A catalog built elsewhere -- by hand with ``pvc repeat-catalog``, say
-- is adopted rather than rebuilt with ``--adopt``, after two checks:

* its header (the Parquet footer's ``ng_repeat_catalog`` metadata) names the
  reference's contigs in order with their lengths and per-contig MD5s (the SAM
  ``M5``, over the uppercased bases), and the toolkit compares those with the
  FASTA's own, read whole. This is the digest check pvc makes when a subcommand
  reads the FASTA; ``pvc dev type-regions`` reads only the ``.fai``, which carries
  no digests, so it cannot make it;
* ``pvc dev type-regions``, run over one base through the reference view, opens the
  catalog: it refuses a file written by another pvc build or in another layout,
  and a contig table (names, order, lengths) other than the ``.fai``'s.

The record then says the catalog was adopted (``origin: adopted``), which
binary verified it, what the header said, and that who built it is not known.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import tempfile
import time
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.errors import CallerExecutionError, InputValidationError, PipelineError
from snp_pipeline.pop_var_caller_cli import (
    CATALOG_ADOPT_WORKFLOW,
    CATALOG_BUILD_WORKFLOW,
    TYPE_REGIONS_SUBCOMMAND,
    sha256_of,
)
from snp_pipeline.project_config import REPEAT_CATALOG_SUFFIX, sibling_repeat_catalog

CATALOG_SUFFIX = REPEAT_CATALOG_SUFFIX
BUILD_RECORD_SUFFIX = ".build.json"
# v1, with origin: built (pvc repeat-catalog run by the toolkit) or adopted
# (built elsewhere, verified by pvc dev type-regions; its builder unknown). A
# built record names pvc's log too (log: path and sha256, as of 04077a95); a
# reader takes a record without it, which an earlier build wrote.
BUILD_RECORD_SCHEMA_VERSION = "pvc-repeat-catalog-build-v1"
# pvc repeat-catalog's log, beside the catalog (its --log default as of
# pop_var_caller 04077a95). pvc refuses to write over one without --force.
CATALOG_LOG_SUFFIX = ".log"
ORIGIN_BUILT = "built"
ORIGIN_ADOPTED = "adopted"
CONTAINER_WORKSPACE = "/workspace"
BUILD_COMMAND = "uv run python -m snp_pipeline.repeat_catalog --reference {reference}"
# A human-genome build takes minutes at one thread; a day says it is stuck.
BUILD_TIMEOUT_SECONDS = 24 * 3600
# type-regions over one base reads the whole FASTA once, for its digests.
ADOPT_VERIFY_TIMEOUT_SECONDS = 3600
ADOPT_VERIFICATION = (
    "the catalog header's contigs (names, order, lengths, per-contig MD5 over the "
    "uppercased bases, as SAM M5) and reference MD5 compared by the toolkit with the "
    "FASTA's own, read whole; then pvc dev type-regions over one base through the reference "
    "view, which opens the catalog only if this pvc build wrote it and its contig table "
    "matches the reference's .fai (type-regions reads the .fai only, so it checks no "
    "digest itself)"
)
# The Parquet footer key pvc writes the catalog's header under (doc/devel/ng/spec/
# repeat_catalog.md §3.4): tab-separated lines, `contig` lines carrying name,
# length and MD5 first.
CATALOG_HEADER_KEY = b"ng_repeat_catalog"


def catalog_path(fasta: Path, declared: Path | None) -> Path:
    """The catalog a reference's runs read: the declared one, else pvc's default."""
    return Path(declared) if declared is not None else sibling_repeat_catalog(fasta)


def catalog_log_path(catalog: Path) -> Path:
    """Where pvc repeat-catalog writes its log: beside the catalog."""
    return Path(f"{catalog}{CATALOG_LOG_SUFFIX}")


def build_record_path(catalog: Path) -> Path:
    return Path(f"{catalog}{BUILD_RECORD_SUFFIX}")


def _build_hint(reference_name: str | None) -> str:
    if reference_name is None:
        return (
            "Build it with `pvc repeat-catalog --reference <fasta> --output <catalog>`, or "
            "with the toolkit from a study root: "
            + BUILD_COMMAND.format(reference="<references entry>")
        )
    return "Build it, from the study root: " + BUILD_COMMAND.format(reference=reference_name)


def require_catalog(catalog: Path, *, reference_name: str | None = None) -> Path:
    """Refuse a run whose catalog has not been built."""
    if Path(catalog).is_file():
        return Path(catalog)
    raise InputValidationError(
        f"There is no repeat catalog at {catalog}. pvc segments every walk, fit and call "
        f"against one, and the toolkit names it explicitly (--catalog). {_build_hint(reference_name)}",
        code="POP_VAR_CALLER_CATALOG_MISSING",
        context={"catalog": str(catalog), "reference": reference_name},
    )


def reference_view_path(catalog: Path, fasta: Path) -> Path:
    """The reference ``pvc dev type-regions`` is given so that it finds ``catalog``.

    type-regions reads ``<reference>.repeats.parquet`` and has no --catalog.
    The FASTA itself when the catalog sits beside it; otherwise the catalog's
    name without its suffix, a link to the FASTA the build makes.
    """
    if Path(os.path.abspath(catalog)) == Path(os.path.abspath(sibling_repeat_catalog(fasta))):
        return Path(fasta)
    name = Path(catalog).name
    if not name.endswith(CATALOG_SUFFIX) or name == CATALOG_SUFFIX:
        raise InputValidationError(
            f"The repeat catalog {catalog} is not named <name>{CATALOG_SUFFIX}. pvc "
            "type-regions finds a catalog only as <reference>.repeats.parquet, so a catalog "
            "kept away from the FASTA is named after the link to the FASTA that sits beside "
            f"it. Rename it, e.g. {Path(catalog).parent / (Path(fasta).name + CATALOG_SUFFIX)}.",
            code="REPEAT_CATALOG_NAME_INVALID",
            context={"catalog": str(catalog)},
        )
    return Path(catalog).with_name(name[: -len(CATALOG_SUFFIX)])


def require_reference_view(
    catalog: Path, *, fasta: Path, fai: Path, reference_name: str | None = None
) -> Path:
    """The reference to hand type-regions, checked to be the FASTA beside ``catalog``."""
    require_catalog(catalog, reference_name=reference_name)
    view = reference_view_path(catalog, fasta)
    problems = []
    for link, target in ((view, Path(fasta)), (Path(f"{view}.fai"), Path(fai))):
        if not link.exists():
            problems.append(f"{link} does not exist")
        elif not os.path.samefile(link, target):
            problems.append(f"{link} is not {target}")
    if problems:
        raise InputValidationError(
            f"The repeat catalog {catalog} has no reference view beside it: "
            f"{'; '.join(problems)}. pvc dev type-regions reads the catalog beside the reference "
            f"it is given, so it is given <catalog without {CATALOG_SUFFIX}>, a link to the "
            f"FASTA, with its .fai. The toolkit's build makes both. {_build_hint(reference_name)}",
            code="REPEAT_CATALOG_REFERENCE_VIEW_INVALID",
            context={"catalog": str(catalog), "view": str(view), "problems": problems},
        )
    return view


def read_build_record(catalog: Path) -> dict[str, object] | None:
    """The catalog's build record, or None when it has none; refused when unreadable."""
    path = build_record_path(catalog)
    if not path.is_file():
        return None
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputValidationError(
            f"Unable to read the repeat catalog's build record {path}: {exc}",
            code="REPEAT_CATALOG_RECORD_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(record, dict) or record.get("schema_version") != BUILD_RECORD_SCHEMA_VERSION:
        raise InputValidationError(
            f"{path} is not a {BUILD_RECORD_SCHEMA_VERSION} build record.",
            code="REPEAT_CATALOG_RECORD_INVALID",
            context={"path": str(path)},
        )
    return record


def catalog_identity(catalog: Path) -> dict[str, object]:
    """What a run records about the catalog it read: path, size, sha256, and who built it."""
    record = read_build_record(catalog)
    sha256 = sha256_of(catalog)
    identity: dict[str, object] = {
        "path": str(catalog),
        "size_bytes": Path(catalog).stat().st_size,
        "sha256": sha256,
        "build_record": None,
    }
    if record is not None:
        identity["build_record"] = {
            "path": str(build_record_path(catalog)),
            # A record for another file says nothing about this one.
            "matches": record.get("sha256") == sha256,
            # built: by the binary named here; adopted: built elsewhere, by a
            # binary not known, and verified by the binary its record names.
            "origin": record.get("origin", ORIGIN_BUILT),
            "caller_binary_sha256": (record.get("caller") or {}).get("caller_binary_sha256"),
            "caller_version": (record.get("caller") or {}).get("caller_version"),
        }
    return identity


# -- building -----------------------------------------------------------------


def workspace_relative(path: Path, workspace: Path) -> Path:
    """``path`` relative to the workspace the development container mounts."""
    absolute = Path(os.path.abspath(path if Path(path).is_absolute() else workspace / path))
    root = Path(os.path.abspath(workspace))
    try:
        return absolute.relative_to(root)
    except ValueError:
        raise InputValidationError(
            f"{path} is outside {root}. pvc runs in the development container, which sees "
            "only the workspace it mounts, so the reference and the catalog have to be "
            "named under it.",
            code="PATH_OUTSIDE_CONTAINER_WORKSPACE",
            context={"path": str(path), "workspace": str(root)},
        ) from None


def container_path(path: Path, workspace: Path) -> str:
    return f"{CONTAINER_WORKSPACE}/{workspace_relative(path, workspace).as_posix()}"


def link_target(target: Path, *, link: Path, workspace: Path) -> str:
    """What a link at ``link`` stores to reach ``target`` in the container as on the host.

    Inside the workspace, a relative path between the two real locations: the
    container mounts the workspace whole. Outside it, the target's real path,
    which a data mount the container makes at the same path reaches.
    """
    real_target = os.path.realpath(target)
    real_root = os.path.realpath(workspace)
    if Path(real_target).is_relative_to(real_root):
        return os.path.relpath(real_target, os.path.realpath(Path(link).parent))
    return real_target


def make_reference_view(
    catalog: Path, *, fasta: Path, fai: Path, workspace: Path, force: bool
) -> Path | None:
    """Link the FASTA and its .fai beside the catalog, under the catalog's name; None if
    the catalog already sits beside the FASTA."""
    view = reference_view_path(catalog, fasta)
    if Path(os.path.abspath(view)) == Path(os.path.abspath(fasta)):
        return None
    for link, target in ((view, Path(fasta)), (Path(f"{view}.fai"), Path(fai))):
        if link.is_symlink() or link.exists():
            if link.exists() and os.path.samefile(link, target):
                continue
            if not force or not link.is_symlink():
                raise InputValidationError(
                    f"{link} exists and is not {target}; the reference view of {catalog} would "
                    "replace it. Remove it, or pass --force to replace a link.",
                    code="REPEAT_CATALOG_REFERENCE_VIEW_EXISTS",
                    context={"link": str(link), "target": str(target)},
                )
            link.unlink()
        link.symlink_to(link_target(target, link=link, workspace=workspace))
        if not os.path.samefile(link, target):
            raise InputValidationError(
                f"{link} was linked to {target} and does not reach it.",
                code="REPEAT_CATALOG_REFERENCE_VIEW_INVALID",
                context={"link": str(link), "target": str(target)},
            )
    return view


def build_command(
    *, fasta: Path, catalog: Path, workspace: Path, threads: int, force: bool
) -> list[str]:
    """``pvc repeat-catalog`` over the FASTA into the catalog, as the container names them."""
    command = [
        "repeat-catalog",
        "--reference",
        container_path(fasta, workspace),
        "--output",
        container_path(catalog, workspace),
        "--threads",
        str(threads),
    ]
    if force:
        command.append("--force")
    return command


def _utc_now() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def refuse_under_source(paths: Sequence[Path], *, source_root: Path | None, workspace: Path) -> None:
    """Refuse to write a catalog, its record or its view under the study's read-only sources."""
    if source_root is None:
        return
    root = Path(
        os.path.realpath(source_root if Path(source_root).is_absolute() else workspace / source_root)
    )
    for path in paths:
        absolute = Path(path) if Path(path).is_absolute() else workspace / path
        if Path(os.path.realpath(absolute)).is_relative_to(root):
            raise InputValidationError(
                f"{path} is under the machine configuration's roots.source ({source_root}), "
                "which a study only reads. The catalog, its build record and its reference "
                "view are written beside each other: declare references.<name>.repeat_catalog "
                "under the data root (e.g. ${data}/pvc/<fasta name>.repeats.parquet).",
                code="REPEAT_CATALOG_UNDER_SOURCE",
                context={"path": str(path), "source_root": str(source_root)},
            )


def _require_reference_files(fasta: Path, fai: Path) -> None:
    for path, what in ((fasta, "FASTA"), (fai, ".fai")):
        if not Path(path).is_file():
            raise InputValidationError(
                f"The reference's {what} {path} does not exist.",
                code="REPEAT_CATALOG_REFERENCE_MISSING",
                context={"path": str(path)},
            )


def _existing_record(catalog: Path, *, force: bool) -> dict[str, object] | None:
    """The catalog's record; with ``force`` an unreadable one counts as none, to be replaced."""
    try:
        return read_build_record(catalog)
    except InputValidationError:
        if force:
            return None
        raise


def _require_record_for_this_reference(
    record: Mapping[str, object], *, catalog: Path, fasta: Path
) -> None:
    """A recorded catalog is reused only for the reference FASTA it was recorded for."""
    recorded = record.get("reference_fasta")
    if isinstance(recorded, str) and os.path.realpath(recorded) == os.path.realpath(fasta):
        return
    raise InputValidationError(
        f"{catalog} is recorded ({build_record_path(catalog)}) for the reference FASTA "
        f"{recorded}, not {fasta}. A catalog's coordinates are its reference's: pass --force "
        "to rebuild it for this one (psps walked under the old one are then refused by pvc), "
        "or name the reference it was built for.",
        code="REPEAT_CATALOG_REFERENCE_MISMATCH",
        context={"catalog": str(catalog), "recorded": recorded, "reference_fasta": str(fasta)},
    )


def write_build_record(catalog: Path, record: Mapping[str, object]) -> Path:
    """Write the record whole or not at all: to a temporary name, then renamed into place."""
    path = build_record_path(catalog)
    staged = Path(f"{path}.tmp")
    staged.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    os.replace(staged, path)
    return path


def build_catalog(
    *,
    reference_name: str,
    fasta: Path,
    fai: Path,
    catalog: Path,
    workspace: Path,
    threads: int,
    force: bool,
    source_root: Path | None = None,
    environ: Mapping[str, str] | None = None,
) -> dict[str, object]:
    """Build (or reuse) the reference's catalog, its reference view and its build record."""
    # Imported here: pop_caller_provenance imports run_caller, which a manifest
    # writer importing this module does not need.
    from snp_pipeline import dev_container
    from snp_pipeline.pop_caller_provenance import (
        measure_caller_provenance,
        pvc_command,
        require_unchanged_caller,
    )

    if threads < 1:
        raise InputValidationError(
            f"--threads must be at least 1, not {threads}.",
            code="REPEAT_CATALOG_THREADS_INVALID",
            context={"threads": threads},
        )
    _require_reference_files(fasta, fai)
    refuse_under_source(
        [catalog, reference_view_path(catalog, fasta)], source_root=source_root, workspace=workspace
    )
    if Path(catalog).exists():
        record = _existing_record(catalog, force=force)
        if not force:
            if record is None or record.get("sha256") != sha256_of(catalog):
                raise InputValidationError(
                    f"{catalog} exists, and no build record ({build_record_path(catalog)}) says "
                    "what built it. Every psp walked under it records it, so it is not replaced "
                    "silently: pass --force to rebuild it (psps walked under the old one are "
                    "then refused by pvc), or --adopt to have pvc verify it and record it as "
                    "it is.",
                    code="REPEAT_CATALOG_UNRECORDED",
                    context={"catalog": str(catalog)},
                )
            _require_record_for_this_reference(record, catalog=catalog, fasta=fasta)
            make_reference_view(catalog, fasta=fasta, fai=fai, workspace=workspace, force=False)
            return {**record, "reused": True}

    caller = measure_caller_provenance(
        "pop_var_caller", workspace=workspace, environ=environ, pvc_workflow=CATALOG_BUILD_WORKFLOW
    )
    arguments = build_command(
        fasta=fasta, catalog=catalog, workspace=workspace, threads=threads, force=force
    )
    command = pvc_command(arguments, environ=environ)
    Path(catalog).parent.mkdir(parents=True, exist_ok=True)
    log = catalog_log_path(catalog)
    if not force:
        # The catalog is absent here (an existing one was reused or refused
        # above), so a log beside it is a failed or removed build's: pvc would
        # refuse to write over it without --force. --force replaces it.
        log.unlink(missing_ok=True)
    started = time.monotonic()
    output = dev_container.run_podman(
        command, what="build the repeat catalog with pvc repeat-catalog", timeout=BUILD_TIMEOUT_SECONDS
    )
    duration = round(time.monotonic() - started, 3)
    require_unchanged_caller(caller)
    require_catalog(catalog, reference_name=reference_name)
    view = make_reference_view(catalog, fasta=fasta, fai=fai, workspace=workspace, force=force)
    record: dict[str, object] = {
        "schema_version": BUILD_RECORD_SCHEMA_VERSION,
        "origin": ORIGIN_BUILT,
        "reference": reference_name,
        "reference_fasta": str(fasta),
        "reference_fai": str(fai),
        "catalog": str(catalog),
        "sha256": sha256_of(catalog),
        "size_bytes": Path(catalog).stat().st_size,
        "reference_view": None if view is None else str(view),
        # pvc's own log of the build; null if it wrote none.
        "log": (
            {"path": str(log), "sha256": sha256_of(log)} if log.is_file() else None
        ),
        "threads": threads,
        "command": [*arguments],
        "executed_command": command,
        "caller": caller.to_metadata(),
        "created_time_utc": _utc_now(),
        "duration_seconds": duration,
        "summary": output.strip().splitlines()[-20:],
    }
    write_build_record(catalog, record)
    return {**record, "reused": False}


def read_catalog_header(catalog: Path) -> dict[str, object]:
    """What the catalog says about itself: its pvc version, criteria and contig table."""
    import pyarrow.parquet as pq

    try:
        metadata = pq.read_metadata(catalog).metadata or {}
    except (OSError, ValueError) as exc:
        raise InputValidationError(
            f"{catalog} is not a readable Parquet file: {exc}",
            code="REPEAT_CATALOG_HEADER_UNREADABLE",
            context={"catalog": str(catalog)},
        ) from exc
    text = metadata.get(CATALOG_HEADER_KEY)
    if text is None:
        raise InputValidationError(
            f"{catalog} has no {CATALOG_HEADER_KEY.decode()} header: it is not a catalog pvc "
            "repeat-catalog wrote.",
            code="REPEAT_CATALOG_HEADER_UNREADABLE",
            context={"catalog": str(catalog)},
        )
    header: dict[str, object] = {}
    contigs: list[tuple[str, int, str]] = []
    try:
        for line in text.decode("utf-8").splitlines():
            key, *values = line.split("\t")
            if key == "contig":
                contigs.append((values[0], int(values[1]), values[2]))
            elif key:
                header[key] = "\t".join(values)
    except (UnicodeDecodeError, IndexError, ValueError) as exc:
        raise InputValidationError(
            f"{catalog}'s {CATALOG_HEADER_KEY.decode()} header is malformed: {exc}",
            code="REPEAT_CATALOG_HEADER_UNREADABLE",
            context={"catalog": str(catalog)},
        ) from exc
    header["contigs"] = contigs
    return header


def require_catalog_of_reference(catalog: Path, *, fasta: Path) -> dict[str, object]:
    """The catalog's contigs and digests must be the FASTA's own; what was compared."""
    # Imported here: hipstr_loci imports this module.
    from snp_pipeline.hipstr_loci import compute_reference_digests

    header = read_catalog_header(catalog)
    digests = compute_reference_digests(Path(fasta))
    recorded = list(header["contigs"])  # type: ignore[arg-type]
    actual = list(digests.contigs)
    problems = []
    if [name for name, _, _ in recorded] != [name for name, _, _ in actual]:
        problems.append(
            f"its contigs are {len(recorded)} ({', '.join(n for n, _, _ in recorded[:3])}...), "
            f"the FASTA's {len(actual)} ({', '.join(n for n, _, _ in actual[:3])}...)"
        )
    else:
        for (name, length, md5), (_, fasta_length, fasta_md5) in zip(recorded, actual):
            if length != fasta_length or md5 != fasta_md5:
                problems.append(
                    f"contig {name} is {length} bp, MD5 {md5} in the catalog and "
                    f"{fasta_length} bp, MD5 {fasta_md5} in the FASTA"
                )
                break
    reference_md5 = header.get("reference_md5")
    if not problems and reference_md5 not in (None, digests.whole_reference_md5):
        problems.append(
            f"its reference MD5 is {reference_md5}, the FASTA's {digests.whole_reference_md5}"
        )
    if problems:
        raise InputValidationError(
            f"{catalog} is not the catalog of {fasta}: {problems[0]}. Its coordinates would "
            "put every tract in the wrong place. Build the catalog for this reference "
            "instead (without --adopt).",
            code="REPEAT_CATALOG_ADOPT_REFUSED",
            context={"catalog": str(catalog), "fasta": str(fasta), "problem": problems[0]},
        )
    return {
        "contigs_compared": len(actual),
        "reference_md5": digests.whole_reference_md5,
        "fasta_sha256": digests.file_sha256,
        "catalog_header": {key: value for key, value in header.items() if key != "contigs"},
    }


def verification_command(*, view: Path, regions: Path, output: Path, workspace: Path) -> list[str]:
    """``pvc dev type-regions`` over ``regions`` through the view: it opens the view's catalog
    against the reference's digests, or refuses."""
    return [
        *TYPE_REGIONS_SUBCOMMAND,
        "--reference",
        container_path(view, workspace),
        "--regions",
        container_path(regions, workspace),
        "--output",
        container_path(output, workspace),
    ]


def _first_contig(fai: Path) -> str:
    for line in Path(fai).read_text(encoding="ascii").splitlines():
        name = line.split("\t", 1)[0]
        if name:
            return name
    raise InputValidationError(
        f"The reference index {fai} names no contig.",
        code="REPEAT_CATALOG_REFERENCE_MISSING",
        context={"path": str(fai)},
    )


def adopt_catalog(
    *,
    reference_name: str,
    fasta: Path,
    fai: Path,
    catalog: Path,
    workspace: Path,
    force: bool,
    source_root: Path | None = None,
    environ: Mapping[str, str] | None = None,
) -> dict[str, object]:
    """Record a catalog built elsewhere, once it is verified; never rebuild it.

    Verified twice: its header's contigs and digests against the FASTA's own
    (``require_catalog_of_reference``), then by pvc dev type-regions opening it
    through the reference view (this build wrote it; its contig table is the
    ``.fai``'s).

    Writes the reference view and the build record (``origin: adopted``), and
    nothing else: the catalog is not touched. A catalog already recorded for
    this reference is reused; one recorded otherwise, or for another file, is
    adopted again only with ``force``.
    """
    from snp_pipeline import dev_container
    from snp_pipeline.pop_caller_provenance import (
        measure_caller_provenance,
        pvc_command,
        require_unchanged_caller,
    )

    _require_reference_files(fasta, fai)
    require_catalog(catalog, reference_name=reference_name)
    view = reference_view_path(catalog, fasta)
    refuse_under_source([catalog, view], source_root=source_root, workspace=workspace)
    container_path(catalog, workspace)
    record = _existing_record(catalog, force=force)
    sha256 = sha256_of(catalog)
    if record is not None and not force:
        if record.get("sha256") != sha256:
            raise InputValidationError(
                f"{catalog} has a build record ({build_record_path(catalog)}) for another file "
                f"(sha256 {record.get('sha256')}, the catalog's is {sha256}). Pass --force to "
                "adopt the catalog as it is now, replacing the record.",
                code="REPEAT_CATALOG_UNRECORDED",
                context={"catalog": str(catalog)},
            )
        _require_record_for_this_reference(record, catalog=catalog, fasta=fasta)
        make_reference_view(catalog, fasta=fasta, fai=fai, workspace=workspace, force=False)
        return {**record, "reused": True}
    if Path(os.path.abspath(view)) == Path(os.path.abspath(fasta)) and not Path(
        f"{fasta}.fai"
    ).is_file():
        raise InputValidationError(
            f"{catalog} sits beside the FASTA, so pvc dev type-regions is handed {fasta} and reads "
            f"{fasta}.fai, which does not exist (it would write one). Index the FASTA where it "
            "is, or keep the catalog away from it.",
            code="REPEAT_CATALOG_REFERENCE_MISSING",
            context={"path": f"{fasta}.fai"},
        )

    caller = measure_caller_provenance(
        "pop_var_caller", workspace=workspace, environ=environ, pvc_workflow=CATALOG_ADOPT_WORKFLOW
    )
    compared = require_catalog_of_reference(catalog, fasta=fasta)
    links = [link for link in (view, Path(f"{view}.fai")) if not link.is_symlink()]
    made = make_reference_view(catalog, fasta=fasta, fai=fai, workspace=workspace, force=force)
    scratch = Path(tempfile.mkdtemp(prefix=".adopt-", dir=Path(catalog).parent))
    try:
        regions = scratch / "verify.bed"
        regions.write_text(f"{_first_contig(fai)}\t0\t1\n", encoding="ascii")
        arguments = verification_command(
            view=view, regions=regions, output=scratch / "typed_regions.tsv", workspace=workspace
        )
        command = pvc_command(arguments, environ=environ)
        try:
            dev_container.run_podman(
                command,
                what=f"verify {catalog} with pvc dev type-regions",
                timeout=ADOPT_VERIFY_TIMEOUT_SECONDS,
            )
        except InputValidationError as exc:
            if made is not None:
                for link in links:
                    if link.is_symlink():
                        link.unlink()
            raise InputValidationError(
                f"pvc refused {catalog} for {fasta}, so it is not adopted: {exc}",
                code="REPEAT_CATALOG_ADOPT_REFUSED",
                context={"catalog": str(catalog), "command": command},
            ) from exc
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    require_unchanged_caller(caller)
    if sha256_of(catalog) != sha256:
        raise CallerExecutionError(
            f"{catalog} changed while pvc verified it; nothing was recorded. Leave it alone "
            "and adopt it again.",
            code="REPEAT_CATALOG_CHANGED_DURING_ADOPTION",
            context={"catalog": str(catalog)},
        )
    adopted: dict[str, object] = {
        "schema_version": BUILD_RECORD_SCHEMA_VERSION,
        "origin": ORIGIN_ADOPTED,
        "reference": reference_name,
        "reference_fasta": str(fasta),
        "reference_fai": str(fai),
        "catalog": str(catalog),
        "sha256": sha256,
        "size_bytes": Path(catalog).stat().st_size,
        "reference_view": None if made is None else str(made),
        # Who built it is not known: the toolkit did not run the build.
        "caller": None,
        "built_by": "unknown: built outside the toolkit and adopted",
        "verification": {
            "how": ADOPT_VERIFICATION,
            "digests": compared,
            "command": [*arguments],
            "executed_command": command,
            "caller": caller.to_metadata(),
        },
        "created_time_utc": _utc_now(),
    }
    write_build_record(catalog, adopted)
    return {**adopted, "reused": False}


def main(argv: Sequence[str] | None = None) -> int:
    from snp_pipeline.project_config import load_machine_config

    parser = argparse.ArgumentParser(
        description=(
            "Build a reference's tandem-repeat catalog with `pvc repeat-catalog`, in the "
            "development container, where the machine configuration's "
            "references.<name>.repeat_catalog says (else <fasta>.repeats.parquet), with its "
            "build record and the reference view type-regions reads. Run from the study root "
            "on the host. An existing catalog with a matching record is reused."
        )
    )
    parser.add_argument("--reference", required=True, help="The references entry to build for.")
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Contigs scanned at once (pvc --threads; memory grows with it). Default 1.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Rebuild an existing catalog (or, with --adopt, record it again); replaces a build "
        "record that cannot be read.",
    )
    parser.add_argument(
        "--adopt",
        action="store_true",
        help="Do not build: verify the existing catalog (its header's contig digests against "
        "the FASTA's, then pvc dev type-regions through the reference view) and record it as "
        "adopted, with its reference view. The catalog itself is not touched.",
    )
    args = parser.parse_args(argv)

    try:
        machine = load_machine_config()
        reference = machine.reference(args.reference)
        catalog = reference.catalog
        common = {
            "reference_name": reference.name,
            "fasta": reference.fasta,
            "fai": reference.fai,
            "catalog": catalog,
            "workspace": Path.cwd(),
            "force": args.force,
            "source_root": machine.source_root,
        }
        if args.adopt:
            record = adopt_catalog(**common)
        else:
            record = build_catalog(threads=args.threads, **common)
    except PipelineError as exc:
        print(f"ERROR [{exc.code}] {exc}", file=sys.stderr, flush=True)
        return exc.exit_code
    if record["reused"]:
        state = "reused"
    elif record.get("origin") == ORIGIN_ADOPTED:
        state = "adopted, its digests and pvc dev type-regions verified"
    else:
        state = f"built in {record['duration_seconds']} s"
    print(f"{catalog}: {state}; sha256 {record['sha256']}")
    if record.get("reference_view"):
        print(f"reference view for pvc dev type-regions: {record['reference_view']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
