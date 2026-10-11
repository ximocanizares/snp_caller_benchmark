"""One thread for the numerical libraries' own thread pools.

OpenMP, OpenBLAS, MKL, BLIS, Accelerate and numexpr read their thread counts
once, when the library loads. A builder that runs N worker processes would
otherwise use N times every core, and a single process gains nothing from the
extra threads on the small matrices the builders multiply (measured: 57 s of
CPU for 3.4 s of wall time, no faster than one thread).

An entry point caps them for its own process by importing
`snp_pipeline.single_threaded` before anything that loads numpy. A value
already in the environment is left as it is: a user who sets one keeps it.
Worker pools spawn their workers with the same environment
(`detail_builds.single_threaded_workers`). Neither module loads numpy.
"""

from __future__ import annotations

import os

SINGLE_THREAD_ENVIRONMENT = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def cap_numerical_threads() -> None:
    """Every `SINGLE_THREAD_ENVIRONMENT` variable the environment does not
    already set, set to one thread. It has an effect only before numpy (or
    another such library) is loaded in this process."""
    for name, value in SINGLE_THREAD_ENVIRONMENT.items():
        os.environ.setdefault(name, value)

