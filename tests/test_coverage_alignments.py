"""The checks and commands shared by the runners that draw downsampled alignments.

Pure planning and checking only: the runners' own tests run the whole flow,
and coverage_single_pass's tests draw real alignments. Names are synthetic.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest

from snp_pipeline.coverage_alignments import (
    AlignmentPlan,
    AlignmentPreparation,
    add_alignment_preparation_options,
    check_budget,
    check_disk_space,
    effective_alignment_preparation,
    estimated_bytes,
    group_arguments,
    measurement_groups,
    module_command,
    parse_alignment_preparation,
    source_coverage_record_path,
    verify_drawn,
    verify_measured,
    writable_failures,
)
from snp_pipeline.coverage_single_pass import CoverageTarget, GroupResources, SinglePassGroup
from snp_pipeline.errors import CoveragePreparationError, InputValidationError
from snp_pipeline.project_config import load_machine_config
from snp_pipeline.resources import budget_from_totals

RESOURCES = GroupResources(decode_threads=2, encode_threads=3, memory_gb_per_output=1.5)


def _group(tmp_path: Path, sample: str, seed: int, *coverages: float) -> SinglePassGroup:
    return SinglePassGroup(
        sample_id=sample,
        source_alignment=tmp_path / f"{sample}.bam",
        reference_fasta=tmp_path / "ref.fa",
        regions_bed=tmp_path / "regions.bed",
        seed=seed,
        targets=tuple(
            CoverageTarget(c, tmp_path / "out" / f"{sample}.{c:g}x.seed{seed}.cram")
            for c in coverages
        ),
        source_coverage_record=tmp_path / "records" / f"{sample}.json",
        resources=RESOURCES,
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    add_alignment_preparation_options(parser)
    return parser


BLOCK = AlignmentPreparation(
    decode_threads=4, encode_threads=2, memory_gb_per_output=1.0, output_bytes_per_base_per_x=0.3
)


def test_flags_replace_the_block_s_keys_one_by_one() -> None:
    args = _parser().parse_args(["--alignment-encode-threads", "5"])

    effective = effective_alignment_preparation(BLOCK, args, config=Path("run.yaml"))

    assert effective.to_metadata() == {**BLOCK.to_metadata(), "encode_threads": 5}


def test_a_key_neither_the_block_nor_a_flag_gives_is_refused_naming_both() -> None:
    args = _parser().parse_args(["--alignment-decode-threads", "1"])

    with pytest.raises(InputValidationError) as raised:
        effective_alignment_preparation(None, args, config=Path("run.yaml"))

    assert raised.value.code == "COVERAGE_ALIGNMENT_PREPARATION_MISSING"
    assert raised.value.context["missing"] == [
        "encode_threads", "memory_gb_per_output", "output_bytes_per_base_per_x",
    ]
    assert "--alignment-output-bytes-per-base-per-x" in str(raised.value)


@pytest.mark.parametrize(
    "flags",
    [["--alignment-decode-threads", "0"], ["--alignment-memory-gb-per-output", "-2"],
     ["--alignment-output-bytes-per-base-per-x", "nan"]],
)
def test_an_invalid_flag_is_refused(flags: list[str]) -> None:
    with pytest.raises(InputValidationError) as raised:
        effective_alignment_preparation(BLOCK, _parser().parse_args(flags), config=Path("r"))
    assert raised.value.code == "COVERAGE_ALIGNMENT_PREPARATION_INVALID"


def test_a_block_is_parsed_through_the_run_config_s_own_error() -> None:
    def invalid(field: str, message: str) -> Exception:
        return ValueError(f"{field}: {message}")

    with pytest.raises(ValueError, match="alignment_preparation.decode_threads"):
        parse_alignment_preparation(
            {**BLOCK.to_metadata(), "decode_threads": "4"}, invalid=invalid
        )
    assert parse_alignment_preparation(BLOCK.to_metadata(), invalid=invalid) == BLOCK


def test_the_source_record_is_named_by_sample_and_regions_under_the_results_root(
    tmp_path: Path,
) -> None:
    config = tmp_path / "machine.yaml"
    config.write_text(f"machine:\n  id: x\nroots:\n  results: {tmp_path}/results\n")
    machine = load_machine_config(config)

    path = source_coverage_record_path(machine, "sampleA", "0123456789abcdef" * 4)

    assert path == tmp_path / "results/coverage_alignments/source_coverage/" \
        "sampleA.0123456789ab.source_coverage.json"


def test_a_group_beyond_the_budget_is_named(tmp_path: Path) -> None:
    small = _group(tmp_path, "sampleA", 1, 5)
    large = _group(tmp_path, "sampleB", 1, 5, 10, 20)

    check_budget([small], budget_from_totals(5, 1.5))
    with pytest.raises(InputValidationError) as raised:
        check_budget([small, large], budget_from_totals(10, 64))

    assert raised.value.code == "COVERAGE_GROUP_EXCEEDS_BUDGET"
    assert "sampleB" in str(raised.value) and "sampleA" not in str(raised.value)
    with pytest.raises(InputValidationError):
        check_budget([small], budget_from_totals(64, 1.0))


def test_the_size_estimate_is_every_target_times_the_regions_times_the_rate(
    tmp_path: Path,
) -> None:
    group = _group(tmp_path, "sampleA", 1, 5, 10)
    assert estimated_bytes(group, regions_bases=1000, bytes_per_base_per_x=0.5) == 7500


def test_every_group_counts_against_the_free_space_of_its_filesystem(tmp_path: Path) -> None:
    groups = (_group(tmp_path, "sampleA", 1, 5, 10), _group(tmp_path, "sampleA", 2, 5, 10))
    plan = AlignmentPlan(groups=groups, reused=(), regions_bases={"sampleA": 10**9},
                         replaced_bytes=4 * 10**9)

    check_disk_space(plan, bytes_per_base_per_x=0.1, free_bytes=lambda path: 3 * 10**9)
    with pytest.raises(CoveragePreparationError) as raised:
        check_disk_space(plan, bytes_per_base_per_x=0.1, free_bytes=lambda path: 2 * 10**9)

    assert raised.value.code == "COVERAGE_DISK_SPACE_INSUFFICIENT"
    message = str(raised.value)
    assert "3.0 GB estimated, 2.0 GB free" in message and "4.0 GB" in message


def test_the_writability_probe_names_what_cannot_be_written(tmp_path: Path) -> None:
    locked = tmp_path / "locked"
    locked.mkdir()
    locked.chmod(0o555)
    try:
        failures = writable_failures([str(tmp_path / "fine" / "deep"), str(locked / "inside")])
    finally:
        locked.chmod(0o755)

    assert [directory for directory, _ in failures] == [str(locked / "inside")]
    assert (tmp_path / "fine" / "deep").is_dir()
    assert not list((tmp_path / "fine" / "deep").iterdir())


def test_one_measurement_per_sample_holds_every_target_its_groups_draw(tmp_path: Path) -> None:
    measured = measurement_groups(
        [
            _group(tmp_path, "sampleA", 1, 5, 10),
            _group(tmp_path, "sampleA", 2, 5, 20),
            _group(tmp_path, "sampleB", 1, 30),
        ]
    )

    assert [(g.sample_id, [t.coverage for t in g.targets]) for g in measured] == [
        ("sampleA", [5, 10, 20]),
        ("sampleB", [30]),
    ]


def test_a_group_s_arguments_say_how_it_runs(tmp_path: Path) -> None:
    group = _group(tmp_path, "sampleA", 7, 5)

    drawing = group_arguments(group, force=True, measure_only=False, execution_lock=False)
    measuring = group_arguments(group, force=True, measure_only=True, execution_lock=True)

    assert drawing[:2] == ["-m", "snp_pipeline.coverage_single_pass"]
    assert "--force" in drawing and "--no-slot" in drawing and "--measure-only" not in drawing
    assert "--measure-only" in measuring and "--force" not in measuring
    assert "--no-slot" not in measuring
    assert drawing[drawing.index("--memory-gb-per-output") + 1] == "1.5"
    assert module_command(["-m", "x"], container="box", container_python="/py") == [
        "podman", "exec", "--workdir", "/workspace", "box", "/py", "-m", "x",
    ]


def test_a_measurement_counts_only_with_a_record_covering_every_target(tmp_path: Path) -> None:
    group = _group(tmp_path, "sampleA", 1, 5, 50)
    assert "missing or unreadable" in verify_measured(group)
    group.source_coverage_record.parent.mkdir(parents=True)
    group.source_coverage_record.write_text(json.dumps({"mean_coverage": 30.0}))
    assert "[50.0] exceed" in verify_measured(group).replace("[50]", "[50.0]")
    group.source_coverage_record.write_text(json.dumps({"mean_coverage": 60.0}))
    assert verify_measured(group) is None


def test_a_group_counts_only_when_every_cell_is_complete(tmp_path: Path) -> None:
    for name in ("sampleA.bam", "ref.fa"):
        (tmp_path / name).write_text("x")
    (tmp_path / "regions.bed").write_text("ctgA\t0\t10\n")
    group = _group(tmp_path, "sampleA", 1, 5)

    problem = verify_drawn(group)

    assert problem is not None and "is missing" in problem
