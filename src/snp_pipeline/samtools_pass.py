"""What a pass that rewrites alignments with samtools shares with another.

`snp_pipeline.coverage_single_pass` (downsampled draws) and
`snp_pipeline.region_cram` (contig or region copies) both read a source's
header, run a samtools pipeline whose children must die with the pass, lock
their outputs, and publish each output atomically. They do it here, each
reporting failures with its own exception class and code prefix
(`PassErrors`): ``COVERAGE_TOOL_UNAVAILABLE`` from one, ``REGION_CRAM_TOOL_
UNAVAILABLE`` from the other.
"""

from __future__ import annotations

import contextlib
import ctypes
import fcntl
import json
import os
import signal
import subprocess
import sys
import threading
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

from snp_pipeline.alignment_header import HEADER_TEXT_ERRORS
from snp_pipeline.errors import PipelineError

# How many trailing characters of a failed process's stderr an error quotes.
STDERR_TAIL_CHARACTERS = 2000
# prctl(2): send this process's children a signal when it dies.
PR_SET_PDEATHSIG = 1


@dataclass(frozen=True)
class PassErrors:
    """How one pass reports a failure: its exception class, and the prefix of
    its codes (``<prefix>_TOOL_UNAVAILABLE`` and so on)."""

    error: type[PipelineError]
    prefix: str

    def __call__(
        self, name: str, message: str, context: dict[str, object] | None = None
    ) -> PipelineError:
        return self.error(message, code=f"{self.prefix}_{name}", context=context or {})


def _tail_of(text: str) -> str:
    return text.strip()[-STDERR_TAIL_CHARACTERS:]


def run_samtools(
    command: Sequence[str],
    *,
    what: str,
    failure: str,
    errors: PassErrors,
    text_errors: str = HEADER_TEXT_ERRORS,
) -> str:
    """``command``'s stdout. A command that cannot start is
    ``<prefix>_TOOL_UNAVAILABLE``; one that fails, ``<prefix>_<failure>``.

    Its output is decoded with ``text_errors``: ``surrogateescape`` by default,
    so a header read here is written back byte for byte.
    """
    try:
        completed = subprocess.run(
            list(command), check=True, capture_output=True, text=True, errors=text_errors
        )
    except OSError as exc:
        raise errors(
            "TOOL_UNAVAILABLE", f"Unable to start {what}: {exc}", {"command": list(command)}
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = _tail_of(exc.stderr or exc.stdout or str(exc))
        raise errors(
            failure,
            f"{what} failed: {detail}",
            {"command": list(command), "return_code": exc.returncode, "detail": detail},
        ) from exc
    return completed.stdout


def samtools_versions(samtools: str, *, errors: PassErrors) -> dict[str, str]:
    """samtools' and htslib's versions, as ``samtools --version`` reports them.

    Read with ``errors="replace"``: a distribution's samtools prints build
    flags that are not always UTF-8 (Debian's ``\\xabBUILDPATH\\xbb``), and a
    version is still a version. Only this text is read so.
    """
    text = run_samtools(
        [samtools, "--version"],
        what="samtools --version",
        failure="TOOL_FAILED",
        errors=errors,
        text_errors="replace",
    )
    versions: dict[str, str] = {}
    for line in text.splitlines():
        words = line.split()
        if len(words) >= 2 and words[0] == "samtools" and "samtools" not in versions:
            versions["samtools"] = words[1]
        if len(words) >= 3 and words[:2] == ["Using", "htslib"]:
            versions["htslib"] = words[2]
    if "samtools" not in versions:
        raise errors(
            "TOOL_FAILED", f"{samtools} --version does not name its version: {text[:200]!r}"
        )
    return versions


def read_header(
    alignment: Path, *, reference_fasta: Path, samtools: str, errors: PassErrors, failure: str
) -> str:
    """``alignment``'s header, every byte kept (`HEADER_TEXT_ERRORS`)."""
    return run_samtools(
        [samtools, "view", "-H", "--no-PG", "-T", str(reference_fasta), str(alignment)],
        what=f"Reading the header of {alignment}",
        failure=failure,
        errors=errors,
    )


# -- child processes ------------------------------------------------------------------------


def _die_with_parent() -> None:  # pragma: no cover - runs in the child
    """Ask the kernel to kill this child when its parent dies (Linux)."""
    with contextlib.suppress(OSError, AttributeError):
        libc = ctypes.CDLL(None, use_errno=True)
        libc.prctl(PR_SET_PDEATHSIG, signal.SIGKILL)


def child_setup() -> Callable[[], None] | None:
    """The ``preexec_fn`` that makes a child die with this process, or None.

    A preexec_fn is unsafe in a multi-threaded process (the child may inherit
    a lock another thread held), so it is set only when this one is not.
    """
    if sys.platform.startswith("linux") and threading.active_count() == 1:
        return _die_with_parent
    return None


def tail(path: Path) -> str:
    """The end of a child's stderr log, for an error message."""
    try:
        return _tail_of(path.read_text(encoding="utf-8", errors="replace"))
    except OSError:
        return ""


def stop(processes: Sequence[subprocess.Popen]) -> None:
    """Kill and reap every process: none may go on writing what is about to be removed."""
    for process in processes:
        with contextlib.suppress(OSError):
            process.kill()
        process.wait()


class PassTerminated(BaseException):
    """SIGTERM or SIGINT: stop every child and remove what was being written."""


def _terminate(signum: int, _frame: object) -> None:
    raise PassTerminated(signum)


@contextlib.contextmanager
def terminations_raise() -> Iterator[None]:
    """Within it, SIGTERM and SIGINT raise `PassTerminated`, which a pass's
    cleanup sees like any exception; the earlier handlers come back after."""
    previous = {
        signum: signal.signal(signum, _terminate) for signum in (signal.SIGTERM, signal.SIGINT)
    }
    try:
        yield
    finally:
        for signum, handler in previous.items():
            signal.signal(signum, handler)


# -- locks and publication ------------------------------------------------------------------


@contextlib.contextmanager
def exclusive_lock(path: Path, *, blocking: bool, errors: PassErrors) -> Iterator[bool]:
    """An exclusive flock on ``path``; yields False when not blocking and busy.

    A lock file that cannot be created is ``<prefix>_OUTPUT_UNWRITABLE``.
    """
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        handle = path.open("a", encoding="utf-8")
    except OSError as exc:
        raise errors(
            "OUTPUT_UNWRITABLE",
            f"Unable to create the lock file {path}: {exc}",
            {"path": str(path), "detail": str(exc)},
        ) from exc
    with handle:
        flags = fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB)
        try:
            fcntl.flock(handle.fileno(), flags)
        except BlockingIOError:
            yield False
            return
        try:
            yield True
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _fsync_file(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def fsync_directory(directory: Path) -> None:
    """Make the renames and removals in ``directory`` durable."""
    descriptor = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def write_text_durably(path: Path, text: str) -> None:
    """Write ``path`` and flush it to disk before it is renamed into place."""
    with path.open("w", encoding="utf-8") as handle:
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())


def write_atomically(path: Path, text: str, *, partial: Path) -> None:
    """Replace ``path`` with ``text`` through ``partial``, durably. Raises OSError."""
    try:
        write_text_durably(partial, text)
        os.replace(partial, path)
        fsync_directory(path.parent)
    except OSError:
        partial.unlink(missing_ok=True)
        raise


def commit_outputs(
    *,
    alignment: tuple[Path, Path],
    index: tuple[Path, Path],
    record: tuple[Path, Path],
    record_payload: dict[str, object],
) -> None:
    """Replace an output with what was written: each pair is (partial, final).

    The old files go first, alignment first, so nothing complete-looking mixes
    old and new files; then the record, the index and the alignment are
    renamed in, the alignment last, so an alignment that exists is complete.
    Every partial file is flushed to disk before its rename, and the directory
    after them. Raises OSError, which the pass reports as its own.
    """
    for _, final in (alignment, index, record):
        final.unlink(missing_ok=True)
    write_text_durably(record[0], json.dumps(record_payload, indent=2) + "\n")
    for partial, _ in (index, alignment):
        _fsync_file(partial)
    for partial, final in (record, index, alignment):
        os.replace(partial, final)
    for directory in dict.fromkeys(final.parent for _, final in (record, index, alignment)):
        fsync_directory(directory)
