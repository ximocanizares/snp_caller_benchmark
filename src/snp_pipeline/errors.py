from __future__ import annotations

from typing import Any


class PipelineError(ValueError):
    """Base error carrying stable machine-readable failure details."""

    default_code = "PIPELINE_FAILED"
    default_stage = "pipeline"
    default_exit_code = 1

    def __init__(
        self,
        message: str,
        *,
        code: str | None = None,
        stage: str | None = None,
        exit_code: int | None = None,
        context: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.code = code or self.default_code
        self.stage = stage or self.default_stage
        self.exit_code = (
            self.default_exit_code if exit_code is None else exit_code
        )
        self.context = context or {}

    def __reduce__(self):
        # Rebuilt from the message alone, as an exception is by default, the
        # code, stage, exit code and context would be lost on the way back
        # from a worker process; the attributes travel with it instead.
        return (type(self), self.args[:1], dict(self.__dict__))


class InputValidationError(PipelineError):
    default_code = "INPUT_VALIDATION_FAILED"
    default_stage = "input_validation"
    default_exit_code = 2


class CallerExecutionError(PipelineError):
    default_code = "CALLER_EXECUTION_FAILED"
    default_stage = "caller_execution"


class OutputValidationError(PipelineError):
    default_code = "OUTPUT_VALIDATION_FAILED"
    default_stage = "output_validation"


class NormalizationError(PipelineError):
    default_code = "NORMALIZATION_FAILED"
    default_stage = "normalization"


class CoveragePreparationError(PipelineError):
    default_code = "COVERAGE_PREPARATION_FAILED"
    default_stage = "coverage_preparation"


class StratificationError(PipelineError):
    default_code = "STRATIFICATION_FAILED"
    default_stage = "stratification"


class ComparisonError(PipelineError):
    default_code = "COMPARISON_FAILED"
    default_stage = "comparison"


class ReportingError(PipelineError):
    default_code = "REPORTING_FAILED"
    default_stage = "reporting"
