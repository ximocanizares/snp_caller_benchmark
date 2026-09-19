from snp_pipeline.errors import (
    CallerExecutionError,
    ComparisonError,
    CoveragePreparationError,
    InputValidationError,
    NormalizationError,
    OutputValidationError,
    PipelineError,
    ReportingError,
    StratificationError,
)


def test_pipeline_error_hierarchy_has_stable_defaults() -> None:
    cases = (
        (InputValidationError, "INPUT_VALIDATION_FAILED", "input_validation", 2),
        (CallerExecutionError, "CALLER_EXECUTION_FAILED", "caller_execution", 1),
        (OutputValidationError, "OUTPUT_VALIDATION_FAILED", "output_validation", 1),
        (NormalizationError, "NORMALIZATION_FAILED", "normalization", 1),
        (
            CoveragePreparationError,
            "COVERAGE_PREPARATION_FAILED",
            "coverage_preparation",
            1,
        ),
        (StratificationError, "STRATIFICATION_FAILED", "stratification", 1),
        (ComparisonError, "COMPARISON_FAILED", "comparison", 1),
        (ReportingError, "REPORTING_FAILED", "reporting", 1),
    )

    for error_type, code, stage, exit_code in cases:
        error = error_type("explicit failure")
        assert isinstance(error, PipelineError)
        assert isinstance(error, ValueError)
        assert error.code == code
        assert error.stage == stage
        assert error.exit_code == exit_code


def test_pipeline_error_accepts_specific_code_and_context() -> None:
    error = InputValidationError(
        "Alignment index is invalid.",
        code="ALIGNMENT_INDEX_INVALID",
        context={"path": "sample.cram.crai"},
    )

    assert error.code == "ALIGNMENT_INDEX_INVALID"
    assert error.context == {"path": "sample.cram.crai"}
