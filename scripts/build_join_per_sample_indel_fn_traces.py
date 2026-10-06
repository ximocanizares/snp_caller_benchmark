#!/usr/bin/env python3
"""Trace join_per_sample's hap.py INDEL errors in one run through the caller.

A thin entry point over `snp_pipeline.join_per_sample_indel_trace.main`; see
that module for what it reads, re-runs and checks. Run from the study root:

    python scripts/build_join_per_sample_indel_fn_traces.py \\
        --accuracy results/trio_benchmark/tables/accuracy.tsv \\
        --coverage 300 --seed 42 --ssr-run-config config/ssr_benchmark.run.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from snp_pipeline.join_per_sample_indel_trace import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
