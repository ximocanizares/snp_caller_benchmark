"""Results of a function over items, in item order, from worker processes.

`parallel_jobs` runs commands; this runs Python work -- a run's quality
fragment, a cell's tables -- in up to N processes and hands the results back
in the order the items were given, holding at most a few of them at a time
whatever the number of items.

The workers are spawned, not forked: the runner that uses them may hold
threads (an earlier thread pool, a numerical library's), and forking a
multi-threaded process can deadlock the child. A spawned worker imports what
it runs, so the function and the items must be importable by name:
module-level functions and dataclasses. A script that is not on the import
path names its directory in ``import_paths``.
"""

from __future__ import annotations

import collections
import multiprocessing
import os
import sys
from collections.abc import Callable, Iterable, Iterator, Sequence
from concurrent.futures import Future, ProcessPoolExecutor
from typing import TypeVar

Item = TypeVar("Item")
Result = TypeVar("Result")


def _prepare_worker(
    import_paths: Sequence[str],
    working_directory: str,
    setup: Callable[[], None] | None = None,
) -> None:
    for path in reversed(import_paths):
        if path not in sys.path:
            sys.path.insert(0, path)
    os.chdir(working_directory)
    if setup is not None:
        setup()


def ordered_results(
    function: Callable[[Item], Result],
    items: Iterable[Item],
    *,
    processes: int,
    in_flight: int | None = None,
    import_paths: Sequence[str] = (),
    worker_setup: Callable[[], None] | None = None,
) -> Iterator[Result]:
    """``function(item)`` for each item, in item order.

    With one process, each item is done here, as it is asked for. With more,
    up to ``in_flight`` items (twice ``processes`` unless given) are handed to
    the workers at a time; a result is yielded when it and every one before
    it are done, so the caller holds at most ``in_flight`` of them, not one
    per item. The first failure is raised, in item order, and cancels what
    has not started; so does a caller that stops reading. ``worker_setup``,
    an importable function, runs once in each worker before its first item
    (never in this process).
    """
    if processes <= 1:
        for item in items:
            yield function(item)
        return
    limit = max(processes, in_flight or 2 * processes)
    pending: collections.deque[Future] = collections.deque()
    remaining = iter(items)
    with ProcessPoolExecutor(
        max_workers=processes,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_prepare_worker,
        initargs=(tuple(import_paths), os.getcwd(), worker_setup),
    ) as pool:
        try:
            for item in remaining:
                pending.append(pool.submit(function, item))
                while len(pending) >= limit:
                    yield pending.popleft().result()
            while pending:
                yield pending.popleft().result()
        except BaseException:
            for future in pending:
                future.cancel()
            pool.shutdown(wait=True, cancel_futures=True)
            raise


def call(function: Callable[[], Result]) -> Result:
    """``function()``: what `ordered_results` runs when each item is a call
    already bound to its arguments (a ``functools.partial``)."""
    return function()
