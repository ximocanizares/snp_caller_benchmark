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

import json
import os
import shutil
import tempfile
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline import dev_container, hipstr, resources, run_caller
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


# What every test sees of "this machine": fixed values, never the /proc of the
# host running the suite, nor a machine configuration its shell exports. A test
# about detection itself calls the functions in snp_pipeline.resources directly,
# or restores them.
FIXTURE_DETECTED_THREADS = 64
FIXTURE_DETECTED_MEMORY_GB = 256.0
FIXTURE_HOST = {
    "hostname": "fixture-host",
    "in_container": False,
    "cpu_model": "fixture CPU",
    "logical_cpus": FIXTURE_DETECTED_THREADS,
    "memory_gb": 320.0,
}


@pytest.fixture(autouse=True)
def this_machine_is_not_read(monkeypatch: pytest.MonkeyPatch) -> None:
    """No test depends on the machine, or the environment, that runs it.

    SNP_PIPELINE_CONFIG is removed (a test that wants one sets it), the caller
    budget's detected ceilings are pinned, and the host block run records carry
    is a fixture's: ``resources.host_description`` reads /proc/cpuinfo through
    ``cpu_model``, and only its own tests, with their own files, reach it.
    """
    monkeypatch.delenv("SNP_PIPELINE_CONFIG", raising=False)
    monkeypatch.setattr(
        resources,
        "detected_execution_ceilings",
        lambda: (FIXTURE_DETECTED_THREADS, FIXTURE_DETECTED_MEMORY_GB),
    )
    for module in (run_caller, hipstr):
        monkeypatch.setattr(module, "host_description", lambda **_: dict(FIXTURE_HOST))


# Set to 1 where samtools must be present (the development container, CI): a
# test that needs it then fails instead of being skipped.
REQUIRE_TOOLS_ENV = "SNP_PIPELINE_REQUIRE_TOOLS"


def required_tool(name: str) -> str:
    """The path of ``name`` on PATH; skipped without it, or failed when
    ``SNP_PIPELINE_REQUIRE_TOOLS=1`` says it must be there."""
    path = shutil.which(name)
    if path is not None:
        return path
    if os.environ.get(REQUIRE_TOOLS_ENV) == "1":
        pytest.fail(f"{name} is not on PATH, and {REQUIRE_TOOLS_ENV}=1 requires it")
    pytest.skip(f"{name} is not on PATH (set {REQUIRE_TOOLS_ENV}=1 to fail instead)")


@pytest.fixture(scope="session")
def samtools() -> str:
    """samtools, for the tests that build and read tiny alignments of their own."""
    return required_tool("samtools")


# How long a test that runs samtools pipes or threads may take before it fails:
# a pass that never sees the end of its input hangs instead of failing.
SAMTOOLS_TEST_SECONDS = 120


@pytest.fixture()
def bounded_run() -> Iterator[None]:
    """Fail, rather than hang, a test that runs samtools pipes or threads."""
    import signal

    def expired(_signum, _frame):
        raise TimeoutError(f"the test ran for {SAMTOOLS_TEST_SECONDS}s")

    previous = signal.signal(signal.SIGALRM, expired)
    signal.alarm(SAMTOOLS_TEST_SECONDS)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


# How long a test that blocks on a caller slot may take before it fails.
BOUNDED_WAIT_SECONDS = 60


@pytest.fixture()
def bounded_wait() -> Iterator[None]:
    """Fail, rather than hang, a test whose own thread blocks on a caller slot.

    A regression in admission (a reservation never pruned, a budget off by
    one) makes an acquire wait forever; SIGALRM turns that into a failure.
    """
    import signal

    def expired(_signum, _frame):
        raise TimeoutError(f"the test blocked for {BOUNDED_WAIT_SECONDS}s")

    previous = signal.signal(signal.SIGALRM, expired)
    signal.alarm(BOUNDED_WAIT_SECONDS)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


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


_TOOLKIT_ROOT = Path(__file__).resolve().parents[1]
# What tools leave beside a checkout on their own; not something a test wrote.
_TOOL_DIRECTORIES = frozenset({".pytest_cache", ".ruff_cache", ".venv", "__pycache__"})


def _toolkit_tree_state() -> set[str]:
    """The checkout's top-level entries, and everything under a results/ in it."""
    state = {path.name for path in _TOOLKIT_ROOT.iterdir()} - _TOOL_DIRECTORIES
    results = _TOOLKIT_ROOT / "results"
    if results.is_dir():
        state |= {
            f"{path.relative_to(_TOOLKIT_ROOT)}@{path.stat().st_mtime_ns}"
            for path in results.rglob("*")
        }
    return state


@pytest.fixture(autouse=True)
def the_toolkit_tree_is_not_written() -> Iterator[None]:
    """Fail any test that writes into this checkout instead of a temporary directory.

    The suite runs on an empty tree, and a test that creates ``results/`` or
    ``data/`` here -- a managed run's ``results/.caller_slots/`` reservation,
    made in whatever the working directory is -- leaves the toolkit holding a study's
    files. Only the top level is compared, plus a ``results/`` should one exist.
    """
    before = _toolkit_tree_state()
    yield
    after = _toolkit_tree_state()
    assert after == before, (
        "the test wrote into the toolkit checkout instead of a temporary directory: "
        f"new {sorted(after - before)}, gone {sorted(before - after)}"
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


# --- The development container, as a population run measures it -------------
#
# A population runner runs on the host and execs every stage into the
# development container, so what it records as its caller is what podman says
# that container runs and mounts. These stand in for podman and git without
# either being installed, the way every podman call already goes through
# dev_container's replaceable reader.

POP_VAR_CALLER_CHECKOUT_MOUNT = "/opt/pop_var_caller"
FAKE_CONTAINER = "snp-pipeline-dev"
FAKE_COMMIT = "a" * 40
FAKE_IMAGE = "localhost/snp-pipeline:py3.13.12"
FAKE_IMAGE_ID = "0123456789abcdef" * 4
FAKE_IMAGE_DIGEST = "sha256:" + "d" * 64
FAKE_GLNEXUS_RELEASE = "v1.4.1-0-g68e25e5"
# The line GLnexus logs first, as a population run's GLnexus stderr shows it.
FAKE_GLNEXUS_HELP = (
    f"[19610] [2026-09-26 11:17:52.745] [GLnexus] [info] glnexus_cli release "
    f"{FAKE_GLNEXUS_RELEASE} Aug 13 2021\n"
    "Usage: glnexus_cli [options] /vcf/file/1 .. /vcf/file/N\n"
)

# What a developer's shell may carry into a test and change what is measured.
PROVENANCE_ENVIRONMENT = (
    "SNP_PIPELINE_IN_CONTAINER",
    "SNP_PIPELINE_CONTAINER_NAME",
    "SNP_PIPELINE_CONTAINER_IMAGE",
    "SNP_PIPELINE_CONTAINER_IMAGE_ID",
    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST",
    "SNP_PIPELINE_CALLER_VERSION",
    "SNP_PIPELINE_CALLER_IMAGE_ID",
    "SNP_PIPELINE_POP_VAR_CALLER_REPO",
    "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR",
)


# What pvc --help lists (pop_var_caller 04077a95): the subcommands the toolkit
# runs, and more; the developer tools under dev.
FAKE_PVC_HELP = (
    "Call SNPs, indels and short tandem repeats.\n\nUsage: pvc [OPTIONS] <COMMAND>\n\n"
    "Commands:\n"
    "  repeat-catalog        Build the reference's repeat catalogue\n"
    "  call-from-alignments  Call samples from their BAM/CRAM files\n"
    "  generate-psps         Store each sample's evidence as a psp file\n"
    "  estimate-parameters   Fit the model's parameters from psp files\n"
    "  call-from-psps        Call samples from their psp files\n"
    "  dev                   Tools for developing and debugging the caller\n"
    "  help                  Print this message\n\nOptions:\n  -h, --help     Print help\n"
)
FAKE_PVC_DEV_HELP = (
    "Tools for developing and debugging the caller\n\nUsage: pvc dev [OPTIONS] <COMMAND>\n\n"
    "Commands:\n"
    "  inspect-psp             What one psp stored over a BED\n"
    "  type-regions            How the reference is divided into repeat ground\n"
    "  estimate-contamination  Contamination estimated on its own\n"
    "  help                    Print this message\n\nOptions:\n  -h, --help  Print help\n"
)
FAKE_PVC_VERSION = "pvc 0.1.0"
# What the binary of the previous command line listed.
OLD_CLI_HELP = (
    "Usage: pop_var_caller <COMMAND>\n\nCommands:\n"
    "  pileup       Stage 1\n  var-calling  Call SNPs\n  help  Print help\n\n"
)
# Each run stage's --help, as the binary the toolkit follows prints it
# (tests/fixtures/pvc_help), and as pop_var_caller a87ce7b6 printed it
# (tests/fixtures/pvc_help_a87ce7b6): a binary with the current subcommands but
# not their current options.
PVC_HELP_FIXTURES = Path(__file__).parent / "fixtures" / "pvc_help"
A87CE7B6_HELP_FIXTURES = Path(__file__).parent / "fixtures" / "pvc_help_a87ce7b6"
RUN_STAGES = ("generate-psps", "estimate-parameters", "call-from-psps")


def stage_help(directory: Path) -> dict[tuple[str, ...], str]:
    """Each run stage's --help in a help fixture directory, by its subcommand path."""
    return {(stage,): (directory / f"{stage}.txt").read_text(encoding="utf-8") for stage in RUN_STAGES}


FAKE_PVC_STAGE_HELP = stage_help(PVC_HELP_FIXTURES)
A87CE7B6_STAGE_HELP = stage_help(A87CE7B6_HELP_FIXTURES)


def pvc_question(command: Sequence[str]) -> tuple[str, ...] | str | None:
    """What a command asks pvc, in the container or where it runs: ``"--version"``, or
    the subcommand path whose ``--help`` it asks (``()`` for the binary's own); None
    if it asks no such thing."""
    for index, word in enumerate(command):
        if str(word).endswith("/target/release/pvc"):
            rest = [str(part) for part in command[index + 1 :]]
            if rest == ["--version"]:
                return "--version"
            if rest and rest[-1] == "--help" and all(not part.startswith("-") for part in rest[:-1]):
                return tuple(rest[:-1])
            return None
    return None


def is_pvc_question(command: Sequence[str]) -> bool:
    """``pvc [<subcommand>...] --help`` or ``pvc --version``, in the container or where
    it runs."""
    return pvc_question(command) is not None


class FakePodman:
    """podman and git as a host-side population run sees them, with neither.

    ``calls`` records every command, so a test can say nothing was asked. git
    answers for the checkout the container mounts and for no other tree: a run
    that read another one would otherwise record that tree's commit. pvc
    answers --version, its --help, ``dev --help`` and each run stage's --help
    (``pvc_stage_help``) as the binary built in that checkout does;
    the binary itself is a file in the checkout, which ``rebuild`` replaces.
    """

    def __init__(self, *, workspace: Path, checkout: Path) -> None:
        self.workspace = workspace
        self.checkout = checkout
        self.name = FAKE_CONTAINER
        self.running = True
        self.commit = FAKE_COMMIT
        self.dirty = False
        self.mounts = {"/workspace": str(workspace), POP_VAR_CALLER_CHECKOUT_MOUNT: str(checkout)}
        self.glnexus_help = FAKE_GLNEXUS_HELP
        self.versions = {
            "freebayes": "version:  v1.3.6",
            "gatk": "The Genome Analysis Toolkit (GATK) v4.6.2.0",
        }
        self.version_directories: list[Path | None] = []
        self.deepvariant = {
            "caller_version": "1.10.0",
            "container_image": "docker.io/google/deepvariant:1.10.0",
            "container_image_id": "fedcba9876543210" * 4,
            "container_image_digest": "sha256:" + "e" * 64,
        }
        self.calls: list[list[str]] = []
        self.pvc_help = FAKE_PVC_HELP
        self.pvc_dev_help = FAKE_PVC_DEV_HELP
        self.pvc_stage_help = dict(FAKE_PVC_STAGE_HELP)
        self.build = 0
        self.rebuild()

    @property
    def binary(self) -> Path:
        return self.checkout / "target" / "release" / "pvc"

    def rebuild(self) -> None:
        """A new build of pvc in the checkout: another binary, by its sha256."""
        self.build += 1
        self.binary.parent.mkdir(parents=True, exist_ok=True)
        self.binary.write_text(f"pvc build {self.build}\n", encoding="ascii")

    def __call__(self, command: Sequence[str], *, what: str, timeout: float | None = None) -> str:
        command = list(command)
        self.calls.append(command)
        if command == ["podman", "inspect", self.name]:
            return json.dumps(
                [
                    {
                        "ImageName": FAKE_IMAGE,
                        "Image": FAKE_IMAGE_ID,
                        "State": {"Running": self.running},
                        "Mounts": [
                            {"Source": source, "Destination": destination, "Type": "bind", "RW": True}
                            for destination, source in self.mounts.items()
                        ],
                    }
                ]
            )
        if command == ["podman", "image", "inspect", "--format", "{{.Digest}}", FAKE_IMAGE_ID]:
            return FAKE_IMAGE_DIGEST + "\n"
        if command[:2] == ["git", "-C"]:
            assert command[2] == str(self.checkout), (
                f"git read {command[2]}, not the checkout the container mounts ({self.checkout})"
            )
            question = command[3:]
            if question == ["rev-parse", "HEAD"]:
                return self.commit + "\n"
            if question == ["status", "--porcelain", "--untracked-files=no"]:
                return " M src/main.rs\n" if self.dirty else ""
            if question == ["log", "-1", "--format=%cI"]:
                return "2026-10-01T10:00:00+02:00\n"
        if command[-3:] == ["bash", "-c", "glnexus_cli --help 2>&1"]:
            return self.glnexus_help
        question = pvc_question(command)
        if question == "--version":
            return FAKE_PVC_VERSION + "\n"
        if question == ():
            return self.pvc_help
        if question == ("dev",):
            return self.pvc_dev_help
        if question in self.pvc_stage_help:
            return self.pvc_stage_help[question]
        raise AssertionError(f"unexpected command {command}")

    def read_caller_version(self, caller: str, *, cwd: Path | None = None) -> str:
        self.version_directories.append(cwd)
        return self.versions[caller]

    def collect_caller_provenance(self, caller: str) -> dict[str, str]:
        assert caller == "deepvariant", caller
        return dict(self.deepvariant)

    def asked_the_container(self) -> bool:
        return any(call[0] in {"podman", "git"} for call in self.calls)


@pytest.fixture()
def fake_podman(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> FakePodman:
    """A running development container that mounts ``tmp_path`` as its workspace."""
    for variable in PROVENANCE_ENVIRONMENT:
        monkeypatch.delenv(variable, raising=False)
    checkout = tmp_path / "pop_var_caller"
    checkout.mkdir()
    fake = FakePodman(workspace=tmp_path, checkout=checkout)
    monkeypatch.setattr(dev_container, "run_podman", fake)
    # raising=False: on a toolkit without it the test fails at its assertion,
    # which says what is missing, rather than here.
    monkeypatch.setattr(run_caller, "read_caller_version", fake.read_caller_version, raising=False)
    monkeypatch.setattr(run_caller, "collect_caller_provenance", fake.collect_caller_provenance)
    return fake
