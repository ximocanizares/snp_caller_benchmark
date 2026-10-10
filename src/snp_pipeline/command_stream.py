"""A command's standard output, one line at a time, as the command writes it.

The readers that stream a tool's output -- ``bcftools view`` over a BCF,
``tabix`` over one contig of a VCF -- share what is easy to get wrong about
it: the command's messages are kept and handed back when it fails, a reader
that stops early stops the command with it without that counting as a
failure, and the child is always waited for.
"""

from __future__ import annotations

import collections
import subprocess
import threading
from collections.abc import Callable, Iterator, Sequence

from snp_pipeline.errors import PipelineError

# How much of a failed command's standard error an error carries, in
# characters: the end of it, where the reason usually is.
STDERR_KEPT = 2000


def _drain(stream, kept: collections.deque) -> None:
    for line in stream:
        kept.append(line)
    stream.close()


def stream_command_lines(
    command: Sequence[str],
    *,
    error: type[PipelineError],
    start_failure: tuple[str, str],
    exit_failure: tuple[Callable[[int], str], str],
    context: dict | None = None,
    error_marker: str | None = None,
) -> Iterator[str]:
    """``command``'s standard output, line by line.

    ``start_failure`` is the message and code of the ``error`` raised when the
    command cannot be started (the reason is appended to the message);
    ``exit_failure`` builds the message from the exit status, and gives the
    code, of the one raised when it exits non-zero. Its standard error is read
    as it is written, so a chatty command never blocks on a full pipe, and
    its end is in that error's context, with ``context``. A command that
    reports an error on standard error and still exits zero -- htslib's
    region parser does, for one -- is caught by ``error_marker``: a line of
    standard error that starts with it fails the read as a non-zero exit
    would. A reader that stops early kills the command and is not an error.
    """
    command = list(command)
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
        )
    except OSError as exc:
        message, code = start_failure
        raise error(
            f"{message}: {exc}", code=code, context={"command": command, **(context or {})}
        ) from exc
    assert process.stdout is not None and process.stderr is not None
    kept: collections.deque[str] = collections.deque(maxlen=200)
    reader = threading.Thread(target=_drain, args=(process.stderr, kept), daemon=True)
    reader.start()
    finished = False
    try:
        yield from process.stdout
        finished = True
    finally:
        if not finished:
            process.kill()
        process.stdout.close()
        return_code = process.wait()
        reader.join()
    stderr = "".join(kept)[-STDERR_KEPT:]
    flagged = error_marker is not None and any(
        line.startswith(error_marker) for line in kept
    )
    if return_code != 0 or flagged:
        build, code = exit_failure
        raise error(
            build(return_code),
            code=code,
            context={
                "command": command,
                "return_code": return_code,
                "stderr": stderr,
                **(context or {}),
            },
        )
