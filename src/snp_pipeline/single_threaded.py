"""Imported for its effect: caps the numerical libraries' thread pools for
this process (`thread_limits.cap_numerical_threads`). An entry point imports it
before any module that loads numpy."""

from snp_pipeline.thread_limits import cap_numerical_threads

cap_numerical_threads()
