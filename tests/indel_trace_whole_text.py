"""hap.py's VCF read whole, as the INDEL error trace read it before plan P3.5.

The trace reads hap.py's VCF a line at a time (`indel_error_trace.read_happy_errors`,
`truth_variants_over`); these read the whole text and every record, the
reference the streaming readers are compared with and the way the
classification tests build their inputs. They are not used by the toolkit.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable

from snp_pipeline.benchmark.indel_error_trace import (
    HAPPY_TRUTH,
    HappyLine,
    numbered_happy_lines,
)


def read_gzip_text(path) -> str:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return handle.read()


def parse_happy_vcf(text: str, *, source: str) -> list[HappyLine]:
    """Every record of hap.py's VCF text."""
    return [line for _number, line in numbered_happy_lines(text.splitlines(), source=source)]


def truth_variants(lines: Iterable[HappyLine]) -> list[HappyLine]:
    """Every truth variant hap.py saw, SNPs included, whatever it decided."""
    return [line for line in lines if line.alleles(HAPPY_TRUTH)]
