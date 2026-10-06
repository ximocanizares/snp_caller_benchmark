"""Where each dashboard page reads its tables from.

Every page takes its root the same way. A variable of its own, when set, names
the directory, relative to the working directory (the study a launcher mounts
at /workspace); otherwise the directory is the page's own one under the
machine configuration's `roots.results`. Pages used to differ: some read the
configured results root, some a variable whose default was `results/...`
relative to the working directory whatever the configuration said, and one
read a study-relative path no variable could move.

| Variable | Default | Pages |
| --- | --- | --- |
| `GIAB_TRIO_BENCHMARK_ROOT` | `<results>/trio_benchmark` | trio, trio summary, Mendelian, caller version |
| `GIAB_REPEATABILITY_ROOT` | `<results>/repeatability` | repeatability |
| `IBS_DASHBOARD_ROOT` | `<results>/ibs_population_benchmark` | population |
| `SSR_DASHBOARD_ROOT` | `<results>/ssr_benchmark` | SSR |

The trio pages read `<root>/tables/`. Where a table's rows point at runs, the
runs are still found under `roots.results`, through the results layout the
table recorded: the variable moves the tables a page reads, not the runs.

`python -m snp_pipeline.reporting.dashboard_roots <part>...` prints
`<roots.results>/<part>/...`, for the shell launchers that write next to the
results (the static exports).
"""

from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Mapping
from pathlib import Path

from snp_pipeline.errors import PipelineError
from snp_pipeline.project_config import results_root

TRIO_BENCHMARK_ROOT_ENV = "GIAB_TRIO_BENCHMARK_ROOT"
REPEATABILITY_ROOT_ENV = "GIAB_REPEATABILITY_ROOT"
POPULATION_ROOT_ENV = "IBS_DASHBOARD_ROOT"
SSR_ROOT_ENV = "SSR_DASHBOARD_ROOT"

# Each variable and the directory under the results root it replaces.
PAGE_ROOTS: dict[str, tuple[str, ...]] = {
    TRIO_BENCHMARK_ROOT_ENV: ("trio_benchmark",),
    REPEATABILITY_ROOT_ENV: ("repeatability",),
    POPULATION_ROOT_ENV: ("ibs_population_benchmark",),
    SSR_ROOT_ENV: ("ssr_benchmark",),
}


def dashboard_root(variable: str, environ: Mapping[str, str] | None = None) -> Path:
    """The directory a page reads: `variable` if set, else its place under the results root.

    An empty value counts as unset: `VAR= launcher` is how a shell clears a
    variable for one command, and reading it as the working directory would
    show whatever tables happen to sit there.
    """
    environment = os.environ if environ is None else environ
    value = environment.get(variable)
    if value:
        return Path(value)
    return results_root(*PAGE_ROOTS[variable])


def trio_benchmark_root(environ: Mapping[str, str] | None = None) -> Path:
    return dashboard_root(TRIO_BENCHMARK_ROOT_ENV, environ)


def trio_tables_root(environ: Mapping[str, str] | None = None) -> Path:
    return trio_benchmark_root(environ) / "tables"


def repeatability_root(environ: Mapping[str, str] | None = None) -> Path:
    return dashboard_root(REPEATABILITY_ROOT_ENV, environ)


def population_root(environ: Mapping[str, str] | None = None) -> Path:
    return dashboard_root(POPULATION_ROOT_ENV, environ)


def ssr_root(environ: Mapping[str, str] | None = None) -> Path:
    return dashboard_root(SSR_ROOT_ENV, environ)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Print <roots.results>/<part>/... from this machine's configuration "
            "(config/machine.local.yaml, or SNP_PIPELINE_CONFIG)."
        )
    )
    parser.add_argument("parts", nargs="*", metavar="part", help="Path parts under the results root.")
    args = parser.parse_args(argv)
    try:
        print(results_root(*args.parts))
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
