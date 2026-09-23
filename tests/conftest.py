"""Shared fixtures, and the one rule that says how a plan may differ from its run.

The data layout is per-machine configuration now, so tests declare a layout of
their own instead of asserting against whichever machine happens to run them.
That is the point of the change: a test pinned to one machine's paths is how
the two checkouts started overwriting each other.

rebound_to_plan lives here rather than in one test module because more than one
stage fingerprints a plan and then runs it, and every one of them owes the same
promise. Stating the promise twice is the shape those tests exist to catch.
"""

from __future__ import annotations

import tempfile
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline.project_config import MachineConfig, load_machine_config

SAMPLES = ("HG002", "HG003", "HG004")

_TEMPLATE = """
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
references:
  grch38_giab:
    fasta: ${{source}}/ref.fa
    repeat_catalog: ${{data}}/ref.repeats.parquet
datasets:
  giab_trio:
    reference: grch38_giab
    samples:
{samples}
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.seed{{seed}}.bam
intervals:
  fixture_regions: ${{data}}/intervals/fixture.bed
"""

_SAMPLE_BLOCK = """\
      {sample}:
        confident_bed: ${{source}}/{sample}.bed
        truth_vcf: ${{source}}/{sample}.truth.vcf.gz
        source_alignment: ${{source}}/{sample}.src.bam
        noinconsistent_bed: ${{source}}/{sample}.noinc.bed
"""


@contextmanager
def recording_scratch_directories(target: str) -> Iterator[list[Path]]:
    """Collect the temporary directories a module makes while the block runs.

    ``target`` is the module's own ``tempfile.TemporaryDirectory``, patched so
    the test learns the scratch directory from the code that made it rather
    than guessing it back out of the commands it is about to check.
    """
    created: list[Path] = []
    real = tempfile.TemporaryDirectory

    def make(*args: object, **kwargs: object) -> tempfile.TemporaryDirectory:
        handle = real(*args, **kwargs)  # type: ignore[arg-type]
        created.append(Path(handle.name))
        return handle

    with patch(target, make):
        yield created


def _inside(argument: str, directories: Sequence[Path]) -> bool:
    try:
        candidate = Path(argument)
    except (TypeError, ValueError):  # pragma: no cover - defensive
        return False
    return any(candidate.is_relative_to(directory) for directory in directories)


def rebound_to_plan(
    executed: Sequence[Sequence[str]],
    planned: Sequence[Sequence[str]],
    *,
    scratch_directories: Sequence[Path],
) -> tuple[tuple[str, ...], ...]:
    """Rewrite the run's scratch paths as the stand-ins the plan names.

    A stage fingerprints a plan and then runs it, and the two are allowed to
    disagree about exactly one thing: where the scratch files live. The plan
    names stand-ins that do not move between runs, because the reuse
    fingerprint hashes them and a temporary directory's name would give every
    run a fingerprint no later run could match. The run names the directory it
    just made.

    So only arguments *under* a scratch directory are rebound, and each one has
    to stand for the same planned path everywhere it appears. Everything else
    -- the flags, their order, the reference, the regions, and every path that
    outlives the run -- is compared as written. Rebinding by position instead,
    from whatever each pass happens to write, substitutes away the very
    differences worth catching: a plan that claims to index a file nothing
    indexes reads as agreement.
    """
    assert len(executed) == len(planned), (
        f"the run made {len(executed)} passes and the plan describes {len(planned)}"
    )
    substitutions: dict[str, str] = {}
    for index, (run, plan) in enumerate(zip(executed, planned, strict=True)):
        assert len(run) == len(plan), (
            f"pass {index}: the run passed {len(run)} arguments and the plan describes "
            f"{len(plan)}\n  run:  {list(run)}\n  plan: {list(plan)}"
        )
        for run_argument, planned_argument in zip(run, plan, strict=True):
            if not _inside(run_argument, scratch_directories):
                continue
            bound = substitutions.setdefault(run_argument, planned_argument)
            assert bound == planned_argument, (
                f"the run's scratch path {run_argument} stands for {bound} in one pass "
                f"and {planned_argument} in another"
            )
    leaked = sorted(
        {
            argument
            for command in planned
            for argument in command
            if _inside(argument, scratch_directories)
        }
    )
    assert not leaked, (
        "the plan names the run's temporary directory, so no later run could match "
        f"the fingerprint it records: {leaked}"
    )
    assert substitutions, (
        "the run named no scratch path, so rebinding proves nothing about it"
    )
    return tuple(
        tuple(substitutions.get(argument, argument) for argument in command)
        for command in executed
    )


@pytest.fixture()
def machine(tmp_path: Path) -> MachineConfig:
    src = tmp_path / "src"
    data = tmp_path / "data"
    (data / "intervals").mkdir(parents=True)
    src.mkdir()
    (src / "ref.fa").write_text("x\n")
    (data / "ref.repeats.parquet").write_text("x\n")
    (data / "intervals" / "fixture.bed").write_text("chr1\t0\t10\n")
    for sample in SAMPLES:
        for suffix in ("bed", "truth.vcf.gz", "src.bam", "noinc.bed"):
            (src / f"{sample}.{suffix}").write_text("x\n")

    config = tmp_path / "machine.yaml"
    config.write_text(
        _TEMPLATE.format(
            root=tmp_path,
            samples="".join(_SAMPLE_BLOCK.format(sample=s) for s in SAMPLES),
        )
    )
    return load_machine_config(config)


# The largest file this scan reads. Fixture trees are small; a file above this
# is a generated blob, and a scratch path inside one is not a provenance record.
_SCAN_SIZE_LIMIT_BYTES = 8 * 1024 * 1024


@pytest.fixture(autouse=True)
def no_record_names_a_removed_scratch_path(
    tmp_path: Path,
) -> Iterator[None]:
    """Fail any test that leaves a record naming a directory the run deleted.

    This is the one property behind three separate defects: a manifest, a
    sidecar or a metadata JSON that spells a command against the temporary
    directory the stage built the artifact in. That directory is the atomic
    write and not the provenance -- it is gone before anyone reads the record,
    and its name is new on every run, so two identical runs would record
    different provenance and a reused run would record something the run that
    produced the artifact never said.

    It is derived rather than listed, in the same way the schema-version check
    is: the scratch directories come from the code under test, by wrapping the
    ``tempfile`` entry points every stage in this package goes through, and the
    records come from whatever the test wrote. A stage added tomorrow that
    records its scratch directory fails this in its own test, with nothing to
    add here.

    What it cannot see, and why:

      * a record written outside ``tmp_path`` -- tests that build their tree in
        a ``TemporaryDirectory`` of their own take the record down with it, so
        there is nothing left to read;
      * a stand-in path that never existed in the first place. The
        normalization plan names ``.normalization.filtered.bcf`` beside its
        output on purpose: the reuse fingerprint hashes those names, and
        hashing a temporary directory's name would give every run a
        fingerprint no later run could match. They are pinned by their own
        tests, because renaming one costs a full recomputation;
      * a step that ran and was not recorded at all. Nothing in a record says
        how many steps it claims to describe, so that half of the property is
        stated per stage, against the argv the run handed out.
    """
    created: list[Path] = []
    real_directory = tempfile.TemporaryDirectory
    real_mkdtemp = tempfile.mkdtemp

    def make_directory(*args: object, **kwargs: object) -> tempfile.TemporaryDirectory:
        handle = real_directory(*args, **kwargs)  # type: ignore[arg-type]
        created.append(Path(handle.name))
        return handle

    def make_mkdtemp(*args: object, **kwargs: object) -> str:
        name = real_mkdtemp(*args, **kwargs)  # type: ignore[arg-type]
        created.append(Path(name))
        return name

    with (
        patch("tempfile.TemporaryDirectory", make_directory),
        patch("tempfile.mkdtemp", make_mkdtemp),
    ):
        yield

    removed = [directory for directory in created if not directory.exists()]
    if not removed:
        return
    violations = [
        f"{record} names {directory}, which the run removed"
        for record, directory in _records_naming(tmp_path, removed)
    ]
    assert not violations, (
        "a record names a directory the run deleted, so it describes a path "
        "nobody can read it against:\n  " + "\n  ".join(violations)
    )


def _records_naming(root: Path, removed: Sequence[Path]) -> Iterator[tuple[Path, Path]]:
    """Yield each file under ``root`` that spells one of the removed directories."""
    needles = [(directory, str(directory).encode("utf-8")) for directory in removed]
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.is_symlink():
            continue
        try:
            if path.stat().st_size > _SCAN_SIZE_LIMIT_BYTES:
                continue
            content = path.read_bytes()
        except OSError:  # pragma: no cover - defensive
            continue
        for directory, needle in needles:
            if needle in content:
                yield path.relative_to(root), directory
                break
