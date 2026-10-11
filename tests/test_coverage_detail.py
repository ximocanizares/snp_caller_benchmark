"""The coverage runner's two tiers: tier 1 as it always was, tier 2 from three
detail draws.

The study is the golden one (`coverage_quality_golden`: three samples, three
callers, 45 runs on synthetic contigs), written with a
``coverage-benchmark-config-v2`` run config that names a draw set of three
seeds, two sampling strata and their boosters, drawn here by the toolkit's
own sampler over the samples' common confident bases. Every run gets a
synthetic hap.py output VCF made from its truth and its calls -- TP, FN, FP,
genotype mismatches, filtered calls, calls outside the confident BED, and a
few undecided ones inside it -- with hap.py's samples and fields, and the
record of the ``-f`` BED a hap.py run writes beside it.

Tier 1 -- accuracy, quality and the five dashboard tables -- is byte for byte
the golden tables a v1 run config writes. Tier 2 is checked against
independent sums: ``accuracy_detail.tsv`` against the per-cell sums of each
record's counts, the per-draw quality rows against the fragment's rows
inside each draw's regions, with each row's annotation the inclusion row
holding it.

One sitting over the study is shared by the tests that only read it
(`detail_study`); a test that changes a study works on a copy of it
(`study_copy`), whose caches the copy keeps fresh.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pytest
import yaml

from conftest import required_tool
from coverage_quality_golden import (
    CONTIG_LENGTHS,
    GOLDEN_DIRECTORY,
    SAMPLES,
    TOOL_VERSIONS,
    TOOLS,
    run_study,
    tool_versions,
    write_study,
)
from detail_fixtures import build_draw_set, repin, write_strata_set, write_text
from snp_pipeline.benchmark.accuracy_detail import (
    load_accuracy_detail_tsv,
    open_accuracy_cells_dataset,
)
from snp_pipeline.benchmark.coverage_benchmark_config import (
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.detail_estimates import load_estimates_tsv, load_spread_rows
from snp_pipeline.benchmark.detail_regions import read_inclusion
from snp_pipeline.benchmark.happy import (
    COUNT_COLUMNS,
    happy_regions_record,
    happy_regions_record_path,
    write_happy_regions_record,
)
from snp_pipeline.benchmark.happy_records import HappyRecord, record_increments
from snp_pipeline.benchmark.quality import QualityRecord
from snp_pipeline.benchmark.quality_detail import open_quality_detail_dataset
from snp_pipeline.benchmark.quality_stream import fragment_rows
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    load_bed,
    merge_intervals,
    subtract_intervals,
)
from snp_pipeline.project_config import load_machine_config, region_sha256

DRAW_SET = Path("config/region_draws/toy_draws.yaml")
SEEDS = (42, 43, 44)
WINDOW = 250
FRAME_CONTIGS = ("ctgA", "ctgB", "ctgA:1")
STRATA = {
    "hp": "ctgA\t300\t420\nctgA\t2600\t2700\nctgB\t900\t1000\nctgA:1\t200\t260\n",
    "tr": "ctgA\t1000\t1500\nctgA\t3900\t4300\nctgB\t1700\t2100\nctgA:1\t700\t900\n",
}
SAMPLING = {"hp": {"priority": 1}, "tr": {"priority": 2}}
TABLES = Path("out/study/tables")
DETAIL_TABLES = TABLES / "detail/toy_draws"
RUNS = 45
BOOTSTRAP_REPLICATES = 200
METRICS = (
    "truth_tp_total",
    "query_tp_total",
    "fp_total",
    "fn_total",
    "recall",
    "precision",
    "f1",
    "genotype_concordance",
)


def _runner():
    """The runner module `run_study` runs, loaded as it loads it."""
    module = sys.modules.get("run_coverage_benchmarks")
    if module is None:
        import importlib.util

        script = Path(__file__).resolve().parents[1] / "scripts" / "run_coverage_benchmarks.py"
        spec = importlib.util.spec_from_file_location("run_coverage_benchmarks", script)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
    return module


class _InStudy:
    """The study's directory as the working directory, as the runner needs."""

    def __init__(self, root: Path) -> None:
        self.root = root

    def __enter__(self):
        self.cwd = Path.cwd()
        os.chdir(self.root)

    def __exit__(self, *exc) -> None:
        os.chdir(self.cwd)


def _main(root: Path, *arguments: str, config: str = "coverage_benchmark.yaml") -> int:
    with _InStudy(root):
        return _runner().main(
            ["--config", config, "--machine-config", "machine.yaml", *arguments]
        )


def _plan(root: Path):
    with _InStudy(root):
        return resolve_coverage_benchmark_plan(
            load_coverage_benchmark_config(Path("coverage_benchmark.yaml")),
            load_machine_config(Path("machine.yaml")),
        )


def _jobs(plan):
    return list(
        _runner().selected_jobs(
            plan=plan,
            samples=plan.config.samples,
            callers=plan.config.callers,
            coverages=plan.config.coverages,
            seeds=plan.config.seeds,
        )
    )


def _edit_config(root: Path, edit) -> None:
    path = root / "coverage_benchmark.yaml"
    mapping = yaml.safe_load(path.read_text(encoding="utf-8"))
    edit(mapping)
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")


# -- the study --------------------------------------------------------------------------


def _frame(root: Path) -> Path:
    """The samples' common confident bases on the contigs the draws tile."""
    common = None
    for sample in SAMPLES:
        intervals = [i for i in load_bed(root / "src" / f"{sample}.bed") if i.chrom in FRAME_CONTIGS]
        common = intervals if common is None else intersect_intervals(common, intervals)
    order = {name: number for number, name in enumerate(CONTIG_LENGTHS)}
    common = sorted(common, key=lambda i: (order[i.chrom], i.start))
    return write_text(
        root / "data" / "frame.bed", "".join(f"{i.chrom}\t{i.start}\t{i.end}\n" for i in common)
    )


def _write_v2_config(root: Path, **outputs) -> None:
    """The golden study's run config, as v2 with the draw set; its name and
    every other value as the golden v1 one, so tier 1's sidecars are its."""
    def edit(mapping):
        mapping["schema_version"] = "coverage-benchmark-config-v2"
        mapping["regions"] = {
            "confident_field": "confident_bed",
            "detail": "config/region_draws/toy_draws.yaml",
            "detail_stratum": "TOY_DRAWS",
            "detail_bootstrap": {"replicates": BOOTSTRAP_REPLICATES},
            "stratification": None,
        }
        mapping["outputs"].update(outputs)

    _edit_config(root, edit)


def _vcf_records(path: Path) -> list[tuple[str, int, str, str, str, str]]:
    """``(chrom, pos, ref, alt, filter, gt)`` of a single-sample VCF."""
    records = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            records.append(
                (fields[0], int(fields[1]), fields[3], fields[4], fields[6], fields[9].split(":")[0])
            )
    return records


def _inside(intervals: dict[str, list[tuple[int, int]]], chrom: str, base: int) -> bool:
    return any(start <= base < end for start, end in intervals.get(chrom, ()))


def _happy_vcf_text(truth, query, confident, rng: random.Random) -> str:
    """A hap.py output VCF of a run: its truth and calls, matched by allele;
    some calls without a truth inside the confident BED left undecided
    (UNK), as vcfeval leaves some it cannot place."""
    def kind(ref: str, alt: str) -> str:
        return "SNP" if len(ref) == 1 and len(alt.split(",")[0]) == 1 else "INDEL"

    by_key = {}
    for chrom, pos, ref, alt, _filter, gt in truth:
        by_key.setdefault((chrom, pos, ref, alt), {})["truth"] = gt
    for chrom, pos, ref, alt, filters, gt in query:
        if gt in ("./.", "0/0", "."):
            continue
        by_key.setdefault((chrom, pos, ref, alt), {})["query"] = (gt, filters)
    lines = []
    for (chrom, pos, ref, alt), sides in by_key.items():
        variant_type = kind(ref, alt)
        outside = not _inside(confident, chrom, pos - 1)
        truth_gt = sides.get("truth")
        query_gt, filters = sides.get("query", (None, "."))
        truth_field = query_field = ".:.:.:NOCALL"
        if truth_gt is not None:
            if outside:
                decision = "UNK"
            elif query_gt is None:
                decision = "FN"
            else:
                decision = "TP" if truth_gt.replace("|", "/") == query_gt.replace("|", "/") else "FN"
            match = "gm" if decision == "TP" else ("am" if query_gt else ".")
            truth_field = f"{truth_gt}:{decision}:{match}:{variant_type}"
        if query_gt is not None:
            if outside or (truth_gt is None and rng.random() < 0.1):
                decision = "UNK"
            elif truth_gt is None:
                decision = "FP"
            else:
                decision = "TP" if truth_gt.replace("|", "/") == query_gt.replace("|", "/") else "FP"
            match = "gm" if decision == "TP" else ("am" if truth_gt else rng.choice(["lm", "."]))
            query_field = f"{query_gt}:{decision}:{match}:{variant_type}"
        lines.append((chrom, pos, f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filters}\t.\t"
                                   f"GT:BD:BK:BVT\t{truth_field}\t{query_field}"))
    order = {name: number for number, name in enumerate(CONTIG_LENGTHS)}
    lines.sort(key=lambda item: (order[item[0]], item[1]))
    header = (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in CONTIG_LENGTHS.items())
        + '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=BD,Number=1,Type=String,Description="Decision">\n'
        '##FORMAT=<ID=BK,Number=1,Type=String,Description="Match kind">\n'
        '##FORMAT=<ID=BVT,Number=1,Type=String,Description="Variant type">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
    )
    return header + "".join(f"{line}\n" for _c, _p, line in lines)


def write_regions_records(root: Path, plan, jobs) -> None:
    """The record a hap.py run writes of its ``-f`` BED: the sample's
    confident BED as it is now."""
    with _InStudy(root):
        for job in jobs:
            bed = plan.confident_bed(job.sample_id)
            write_happy_regions_record(
                happy_regions_record_path(
                    plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
                ),
                happy_regions_record(bed, regions_sha256=region_sha256(bed)),
            )


def _write_happy_vcfs(root: Path, plan) -> None:
    jobs = _jobs(plan)
    with _InStudy(root):
        for job in jobs:
            confident: dict[str, list[tuple[int, int]]] = defaultdict(list)
            for interval in load_bed(plan.confident_bed(job.sample_id)):
                confident[interval.chrom].append((interval.start, interval.end))
            text = _happy_vcf_text(
                _vcf_records(plan.truth_vcf(job.sample_id)),
                _vcf_records(plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)),
                confident,
                random.Random(f"{job.label}"),
            )
            vcf = plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
            plain = vcf.with_suffix("")
            plain.write_text(text, encoding="utf-8")
            with vcf.open("wb") as handle:
                subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=handle)
            plain.unlink()
            subprocess.run(["tabix", "-f", "-p", "vcf", str(vcf)], check=True)
    write_regions_records(root, plan, jobs)


def write_detail_study(root: Path, **outputs):
    """The golden study with a v2 run config, its draw set and hap.py VCFs;
    return the resolved plan (not attached)."""
    write_study(root)
    with _InStudy(root):
        strata = write_strata_set(root / "sampler", STRATA, SAMPLING, samples=list(SAMPLES))
        build_draw_set(
            DRAW_SET,
            fai=Path("src/ref.fa.fai"),
            frame_bed=_frame(root).relative_to(root),
            output_dir=Path("data/draws"),
            window_bp=WINDOW,
            seeds=SEEDS,
            count=6,
            contigs=list(FRAME_CONTIGS),
            strata=strata,
            cells_per_draw={"hp": 3, "tr": 3},
        )
    _write_v2_config(root, **outputs)
    plan = _plan(root)
    _write_happy_vcfs(root, plan)
    return plan


def _require_tools() -> None:
    for tool in TOOLS:
        required_tool(tool)
    recorded = (GOLDEN_DIRECTORY / TOOL_VERSIONS).read_text(encoding="utf-8")
    assert tool_versions() == recorded, "the golden tables were written with other tools"


@pytest.fixture(scope="module")
def detail_study(tmp_path_factory):
    """One v2 sitting over the study, kept for the tests that only read it."""
    _require_tools()
    root = tmp_path_factory.mktemp("detail_study")
    plan = write_detail_study(root, quality_storage="tsv")
    assert run_study(root) == 0
    return root, plan


@pytest.fixture()
def study_copy(detail_study, tmp_path):
    """A copy of the module's study, its caches fresh (modification times
    kept), for a test that changes it."""
    root, _ = detail_study
    copy = tmp_path / "study"
    shutil.copytree(root, copy, symlinks=True)
    return copy, _plan(copy)


# -- tier 1 -----------------------------------------------------------------------------


def test_tier_1_is_the_golden_v1_tables_byte_for_byte(detail_study) -> None:
    from test_coverage_quality_golden import assert_matches_golden

    root, _plan_ = detail_study

    assert_matches_golden(root)


def test_a_v2_config_without_detail_writes_the_golden_tier_1(tmp_path: Path) -> None:
    from test_coverage_quality_golden import assert_matches_golden

    _require_tools()
    write_study(tmp_path)

    def edit(mapping):
        mapping["schema_version"] = "coverage-benchmark-config-v2"
        mapping["regions"] = {"confident_field": "confident_bed", "detail": None}
        mapping["outputs"]["quality_storage"] = "tsv"

    _edit_config(tmp_path, edit)

    assert run_study(tmp_path) == 0

    assert_matches_golden(tmp_path)
    assert not (tmp_path / TABLES / "detail").exists()
    summary = json.loads((tmp_path / TABLES / "coverage_benchmark_run_summary.json").read_text())
    assert "detail" not in summary


# -- accuracy_detail --------------------------------------------------------------------


def _happy_records(path: Path) -> list[HappyRecord]:
    records = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            truth = fields[9].split(":")
            query = fields[10].split(":")
            records.append(
                HappyRecord(
                    fields[0],
                    int(fields[1]),
                    fields[6] in ("PASS", "."),
                    (truth[1], truth[3], truth[2]),
                    (query[1], query[3], query[2]),
                )
            )
    return records


def _inclusion(root: Path, seed: int):
    return read_inclusion(root / "data" / "draws" / f"toy_draws.d{seed}.inclusion.tsv")


def _cell_of(rows, chrom: str, base: int):
    for row in rows:
        if row.contig == chrom and row.start <= base < row.end:
            return row
    return None


SCOPE_KEYS = [("tile_draw", "*"), *(("stratum", s) for s in ("hp", "tr", "rest"))]


def _in_scope(row, scope: str, stratum: str) -> bool:
    return row.in_tiles if scope == "tile_draw" else row.stratum == stratum


def test_accuracy_detail_is_the_per_cell_sum_of_each_record_s_counts(detail_study) -> None:
    root, plan = detail_study
    table = load_accuracy_detail_tsv(root / DETAIL_TABLES / "accuracy_detail.tsv")
    found = {
        (r.accuracy.run_id, r.accuracy.caller, r.region_draw, r.scope, r.sampling_stratum,
         r.accuracy.variant_type, r.accuracy.filter_mode): r
        for r in table
    }
    jobs = _jobs(plan)
    # Every run, draw, scope (the tile draw and each stratum), type and filter.
    assert len(table) == len(jobs) * len(SEEDS) * 4 * 2 * 2
    assert {r.accuracy.region_stratum for r in table} == {"TOY_DRAWS"}
    totals = Counter()
    for seed in SEEDS:
        label = f"toy_draws/d{seed}"
        rows = _inclusion(root, seed)
        for job in jobs:
            expected: dict[tuple[str, str, str, str], Counter] = defaultdict(Counter)
            for record in _happy_records(
                root / plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
            ):
                cell = _cell_of(rows, record.chrom, record.pos - 1)
                if cell is None:
                    continue
                for variant_type, mode, count in record_increments(record):
                    for scope, stratum in SCOPE_KEYS:
                        if _in_scope(cell, scope, stratum):
                            expected[(scope, stratum, variant_type, mode)][COUNT_COLUMNS[count]] += 1
            run_id = plan.run_id(job.sample_id, job.caller, job.coverage, job.seed)
            for scope, stratum in SCOPE_KEYS:
                cells = [r for r in rows if _in_scope(r, scope, stratum)]
                for variant_type in ("SNP", "INDEL"):
                    for mode in ("ALL", "PASS"):
                        row = found[(run_id, job.caller, label, scope, stratum, variant_type, mode)]
                        counts = expected[(scope, stratum, variant_type, mode)]
                        accuracy = row.accuracy
                        query_tp = counts["QUERY.TOTAL"] - counts["QUERY.FP"] - counts["QUERY.UNK"]
                        assert accuracy.truth_tp == counts["TRUTH.TP"]
                        assert accuracy.fn == counts["TRUTH.FN"]
                        assert accuracy.fp == counts["QUERY.FP"]
                        assert accuracy.query_tp == query_tp
                        assert accuracy.genotype_concordance == (
                            query_tp / (query_tp + counts["FP.gt"])
                            if query_tp + counts["FP.gt"]
                            else None
                        )
                        assert row.domain_bases == sum(r.end - r.start for r in cells)
                        assert row.domain_cells == len(
                            {(r.contig, r.tile_start, r.stratum) for r in cells}
                        )
                        totals.update(counts)
    # The study is not degenerate: every count the rows are made of occurs.
    for column in COUNT_COLUMNS:
        assert totals[column] > 0, column


# The sampler's draw of seed 42 over the study's frame, by scope, as its
# inclusion table lists it: (cells, bases).
# Checked by hand against data/draws/toy_draws.d42.inclusion.tsv: eight
# cells of its five drawn tiles, and the four boosted cells besides.
LITERAL_D42_SIZES = {
    ("tile_draw", "*"): (8, 1350),
    ("stratum", "hp"): (4, 260),
    ("stratum", "tr"): (5, 900),
    ("stratum", "rest"): (5, 1000),
}


def test_a_draw_s_domain_sizes_are_its_cells(detail_study) -> None:
    root, _plan_ = detail_study
    table = load_accuracy_detail_tsv(root / DETAIL_TABLES / "accuracy_detail.tsv")
    sizes = {
        (r.scope, r.sampling_stratum): (r.domain_cells, r.domain_bases)
        for r in table
        if r.region_draw == "toy_draws/d42"
    }

    assert sizes == LITERAL_D42_SIZES


def test_the_stratum_rows_add_up_to_every_cell_and_the_tile_draw_to_its_own(
    detail_study,
) -> None:
    root, _plan_ = detail_study
    table = load_accuracy_detail_tsv(root / DETAIL_TABLES / "accuracy_detail.tsv")
    groups: dict[tuple, dict[tuple[str, str], object]] = defaultdict(dict)
    for r in table:
        a = r.accuracy
        key = (a.run_id, a.caller, r.region_draw, a.variant_type, a.filter_mode)
        groups[key][(r.scope, r.sampling_stratum)] = r
    inclusions = {f"toy_draws/d{seed}": _inclusion(root, seed) for seed in SEEDS}
    for (_run, _caller, label, _type, _mode), rows in groups.items():
        tile_draw = rows.pop(("tile_draw", "*"))
        inclusion = inclusions[label]
        assert tile_draw.domain_bases == sum(r.end - r.start for r in inclusion if r.in_tiles)
        assert sum(r.domain_bases for r in rows.values()) == sum(
            r.end - r.start for r in inclusion
        )
        for name in ("truth_tp", "query_tp", "fp", "fn"):
            assert getattr(tile_draw.accuracy, name) <= sum(
                getattr(r.accuracy, name) for r in rows.values()
            )


def _parquet_rows(path: Path) -> list[dict]:
    import pyarrow.parquet as pq

    return pq.read_table(path).to_pylist()


def test_the_published_cell_counts_are_the_table_s_cells(detail_study) -> None:
    """``accuracy_cells/`` is what delivery 2 reads: every cell with a count,
    its bases, and the run in the sidecar; its sums are the table's."""
    root, _plan_ = detail_study
    detail = root / DETAIL_TABLES
    sidecar = json.loads((detail / "accuracy_cells.metadata.json").read_text(encoding="utf-8"))
    files = sidecar["dataset"]["files"]
    assert len(files) == RUNS * len(SEEDS)
    assert files[0]["path"].startswith("d42/")
    assert {entry["region_draw"] for entry in files} == {f"toy_draws/d{s}" for s in SEEDS}
    table = load_accuracy_detail_tsv(detail / "accuracy_detail.tsv")
    by_key = {
        (r.accuracy.run_id, r.accuracy.caller, r.region_draw, r.sampling_stratum,
         r.accuracy.variant_type, r.accuracy.filter_mode): r
        for r in table
        if r.scope == "stratum"
    }
    entry = next(e for e in files if e["caller"] == "gatk" and e["region_draw"] == "toy_draws/d43")
    selected = (
        open_accuracy_cells_dataset(detail, region_draws=["toy_draws/d43"], callers=["gatk"])
        .to_table()
        .to_pylist()
    )
    own = _parquet_rows(detail / "accuracy_cells" / entry["path"])
    assert own and all(row in selected for row in own)
    bases = Counter()
    for row in _inclusion(root, 43):
        bases[(row.contig, row.tile_start, row.stratum)] += row.end - row.start
    sums: dict[tuple, Counter] = defaultdict(Counter)
    for row in own:
        cell = (row["contig"], row["tile_start"], row["sampling_stratum"])
        assert row["cell_bases"] == bases[cell]
        sums[(row["sampling_stratum"], row["variant_type"], row["filter_mode"])].update(
            {"truth_tp": row["truth_tp"], "fp": row["query_fp"]}
        )
    for (stratum, variant_type, mode), counted in sums.items():
        row = by_key[(entry["run_id"], "gatk", "toy_draws/d43", stratum, variant_type, mode)]
        assert (row.accuracy.truth_tp, row.accuracy.fp) == (counted["truth_tp"], counted["fp"])


# -- the weighted estimates and the spread ---------------------------------------------


def _cells_of(root: Path, entry: dict) -> list[dict]:
    return _parquet_rows(root / DETAIL_TABLES / "accuracy_cells" / entry["path"])


def test_the_estimates_are_horvitz_thompson_sums_of_each_draw_s_cells(detail_study) -> None:
    root, _plan_ = detail_study
    detail = root / DETAIL_TABLES
    estimates = load_estimates_tsv(detail / "accuracy_detail_estimates.tsv")
    # Every run, draw, domain (the frame, then each stratum), type, filter
    # and metric.
    assert len(estimates) == RUNS * len(SEEDS) * 4 * 2 * 2 * len(METRICS)
    assert {r.region_stratum for r in estimates} == {"TOY_DRAWS"}
    assert {(r.bootstrap_replicates, r.confidence_level) for r in estimates} == {
        (BOOTSTRAP_REPLICATES, 0.95)
    }
    record = yaml.safe_load((root / DRAW_SET).read_text())
    primary = f"toy_draws/{record['primary']}"
    assert {r.region_draw for r in estimates if r.is_primary} == {primary}
    by_key = {
        (r.run_id, r.caller, r.region_draw, r.sampling_stratum, r.variant_type, r.filter_mode,
         r.metric): r
        for r in estimates
    }
    unweighted = {
        (r.accuracy.run_id, r.accuracy.caller, r.region_draw, r.sampling_stratum,
         r.accuracy.variant_type, r.accuracy.filter_mode): r
        for r in load_accuracy_detail_tsv(detail / "accuracy_detail.tsv")
        if r.scope == "stratum"
    }
    files = json.loads((detail / "accuracy_cells.metadata.json").read_text())["dataset"]["files"]
    for entry in files:
        sums: dict[tuple, Counter] = defaultdict(Counter)
        events: dict[tuple, Counter] = defaultdict(Counter)
        for row in _cells_of(root, entry):
            weight = 1.0 / row["inclusion_probability"]
            for stratum in ("*", row["sampling_stratum"]):
                key = (stratum, row["variant_type"], row["filter_mode"])
                sums[key]["fn_total"] += row["truth_fn"] * weight
                sums[key]["truth_tp_total"] += row["truth_tp"] * weight
                sums[key]["fp_total"] += row["query_fp"] * weight
                events[key]["recall"] += row["truth_tp"] + row["truth_fn"]
        for (stratum, variant_type, mode), totals in sums.items():
            for metric in ("fn_total", "truth_tp_total", "fp_total"):
                found = by_key[(entry["run_id"], entry["caller"], entry["region_draw"], stratum,
                                variant_type, mode, metric)]
                assert found.estimate == pytest.approx(totals[metric], rel=1e-12)
            found = by_key[(entry["run_id"], entry["caller"], entry["region_draw"], stratum,
                            variant_type, mode, "recall")]
            assert found.sample_events == events[(stratum, variant_type, mode)]["recall"]
            assert found.few_events == (found.sample_events < 20)
    # A stratum's rates are its plain ratios: one π within a stratum; an
    # empty denominator is undefined here, 0 in the unweighted table.
    for key, row in unweighted.items():
        for metric in ("recall", "precision", "f1"):
            found = by_key[(*key, metric)]
            if found.estimate is None:
                assert getattr(row.accuracy, metric) == 0.0
                assert found.sample_events == 0 or metric == "f1"
            else:
                assert found.estimate == pytest.approx(getattr(row.accuracy, metric), abs=1e-12)
        found = by_key[(*key, "fn_total")]
        assert (found.domain_cells, found.domain_bases) == (row.domain_cells, row.domain_bases)
    assert any(r.estimate is None for r in estimates if r.metric == "precision")
    # Intervals hold their rates, and are wider than nothing somewhere.
    rates = [r for r in estimates if r.metric in ("recall", "precision") and r.ci_low is not None]
    assert all(r.ci_low - 1e-12 <= r.estimate <= r.ci_high + 1e-12 for r in rates)
    assert any(r.ci_high > r.ci_low for r in rates)
    populations = {
        r.sampling_stratum: r.population_cells for r in estimates if r.region_draw.endswith("d42")
    }
    assert populations == {
        "*": sum(body["population_cells"] for body in record["strata"].values()),
        **{name: body["population_cells"] for name, body in record["strata"].items()},
    }


def test_the_runner_s_intervals_are_the_draw_s_own_stream(detail_study) -> None:
    """One run's draw, estimated again from its published cells with the
    design its draw set records and the run's own replicate stream: the
    table's estimates, standard errors and intervals exactly."""
    import numpy as np

    from snp_pipeline.benchmark.detail_estimates import (
        BootstrapSettings,
        DrawDesign,
        estimate_draw,
        read_cell_arrays,
        replicate_seed,
    )
    from snp_pipeline.benchmark.region_sampling import load_draw_set

    root, plan = detail_study
    detail = root / DETAIL_TABLES
    entry = json.loads((detail / "accuracy_cells.metadata.json").read_text())["dataset"]["files"][4]
    draw_set = load_draw_set(root / DRAW_SET)
    key = entry["region_draw"].rsplit("/", 1)[1]
    strata = ("hp", "tr", "rest")
    design = DrawDesign.of_draw(draw_set.record, key, strata)
    draw = draw_set.record["draws"][key]
    assert design.tiles == draw["tiles"]["tiles"] == 6
    assert {s.stratum_id: s.booster_cells for s in design.strata} == {
        "hp": draw["cells"]["hp"]["cells"], "tr": draw["cells"]["tr"]["cells"], "rest": 0
    }
    cells = read_cell_arrays(detail / "accuracy_cells" / entry["path"], strata)
    settings = BootstrapSettings(replicates=BOOTSTRAP_REPLICATES)
    rng = np.random.Generator(
        np.random.PCG64(replicate_seed(0, entry["region_draw"], entry["run_id"], entry["caller"]))
    )
    expected = estimate_draw(cells, design, settings, rng=rng)
    table = [
        r
        for r in load_estimates_tsv(detail / "accuracy_detail_estimates.tsv")
        if (r.run_id, r.caller, r.region_draw)
        == (entry["run_id"], entry["caller"], entry["region_draw"])
    ]
    assert [
        (r.sampling_stratum, r.variant_type, r.filter_mode, r.metric, r.estimate,
         r.standard_error, r.ci_low, r.ci_high, r.sample_events, r.nonzero_units)
        for r in table
    ] == [
        (e.sampling_stratum, e.variant_type, e.filter_mode, e.metric, e.estimate,
         e.standard_error, e.ci_low, e.ci_high, e.sample_events, e.nonzero_units)
        for e in expected
    ]


def test_the_spread_table_sets_each_draw_beside_every_draw(detail_study) -> None:
    root, _plan_ = detail_study
    detail = root / DETAIL_TABLES
    estimates = load_estimates_tsv(detail / "accuracy_detail_estimates.tsv")
    rows = load_spread_rows(detail / "detail_draw_spread.tsv")
    # One row per defined estimate.
    assert len(rows) == sum(1 for r in estimates if r.estimate is not None) < len(estimates)
    by_estimate = {
        (r.run_id, r.caller, r.region_draw, r.sampling_stratum, r.variant_type, r.filter_mode,
         r.metric): r
        for r in estimates
    }
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in rows:
        groups[(row["run_id"], row["caller"], row["variant_type"], row["filter_mode"],
                row["sampling_stratum"], row["metric"])].append(row)
        estimate = by_estimate[(row["run_id"], row["caller"], row["region_draw"],
                                row["sampling_stratum"], row["variant_type"], row["filter_mode"],
                                row["metric"])]
        assert (row["sample_events"], row["nonzero_units"], row["domain_cells"]) == (
            str(estimate.sample_events), str(estimate.nonzero_units), str(estimate.domain_cells)
        )
        assert row["few_events"] == str(estimate.few_events).lower()
        assert row["is_primary"] == str(estimate.is_primary).lower()
    order = [f"toy_draws/d{s}" for s in SEEDS]
    for members in groups.values():
        draws = [m["region_draw"] for m in members]
        assert draws == [label for label in order if label in draws]
        values = [float(m["estimate"]) for m in members]
        assert {m["draws"] for m in members} == {str(len(values))}
        assert float(members[0]["draws_mean"]) == pytest.approx(
            sum(values) / len(values), rel=1e-12
        )
        assert float(members[0]["draws_min"]) == min(values)
        errors = [m["standard_error"] for m in members]
        if all(errors):
            expected = (sum(float(e) ** 2 for e in errors)) ** 0.5 / len(errors)
            assert float(members[0]["draws_mean_se"]) == pytest.approx(expected, rel=1e-12)
        else:
            assert members[0]["draws_mean_se"] == ""
        assert {(m["census"], m["census_covered"]) for m in members} == {("", "")}
    sidecar = json.loads((detail / "detail_draw_spread.tsv.metadata.json").read_text())
    assert sidecar["parameters"]["census"] is False
    estimates_sidecar = json.loads(
        (detail / "accuracy_detail_estimates.tsv.metadata.json").read_text()
    )
    assert estimates_sidecar["parameters"]["bootstrap"]["replicates"] == BOOTSTRAP_REPLICATES
    assert estimates_sidecar["estimation"]["seed"] == 0
    assert estimates_sidecar["estimation"]["few_events_below"] == 20
    assert estimates_sidecar["estimation"]["numpy"]
    sources = estimates_sidecar["sources"]
    assert len(sources) == RUNS * len(SEEDS)
    for source in sources.values():
        cells = root / source["cells"]["path"]
        assert source["cells"]["sha256"] == hashlib.sha256(cells.read_bytes()).hexdigest()
        assert len(source["regions"]["sha256"]) == 64
    cache = next(root.rglob("estimates/*/*.parquet.metadata.json"))
    parameters = json.loads(cache.read_text())["parameters"]
    assert {"numpy", "design", "bootstrap", "run_id", "caller", "sample_id", "coverage",
            "seed"} <= set(parameters)


def _with_census(copy: Path) -> None:
    """The run config asks for the census, and the study's machine declares
    the strata release its partition is rebuilt from."""
    machine = copy / "machine.yaml"
    machine.write_text(
        machine.read_text(encoding="utf-8")
        + "stratification_sources:\n  synthetic_release:\n"
        + f"    index: {copy / 'sampler' / 'strata_release' / 'index.tsv'}\n",
        encoding="utf-8",
    )
    _edit_config(copy, lambda mapping: mapping["regions"].update(detail_census=True))


def test_the_census_counts_every_cell_of_the_frame_and_calibrates_the_draws(
    study_copy, capsys
) -> None:
    copy, plan = study_copy
    _with_census(copy)
    capsys.readouterr()

    assert run_study(copy) == 0

    output = capsys.readouterr().out
    assert "BUILD census regions" in output
    assert f"DETAIL CENSUS 0 run draws reused, {RUNS} to build" in output
    assert "DETAIL ACCURACY 135 run draws reused, 0 to build" in output
    # The estimates first, then the census, then the spread.
    assert output.index("accuracy detail estimates") < output.index("BUILD census regions")
    assert output.index("BUILD census regions") < output.index("detail draw spread")
    detail = copy / DETAIL_TABLES
    census = load_accuracy_detail_tsv(detail / "accuracy_detail_census.tsv")
    assert len(census) == RUNS * 4 * 2 * 2
    assert {r.region_draw for r in census} == {"toy_draws/census"}
    assert {r.scope for r in census} == {"frame", "stratum"}
    # The whole frame's counts are every hap.py record whose POS base is in it.
    frame = load_bed(copy / "data" / "frame.bed")
    whole = {
        (r.accuracy.run_id, r.accuracy.caller, r.accuracy.variant_type, r.accuracy.filter_mode): r
        for r in census
        if r.scope == "frame"
    }
    frame_bases = sum(i.end - i.start for i in frame)
    assert {r.domain_bases for r in whole.values()} == {frame_bases}
    starts: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for interval in frame:
        starts[interval.chrom].append((interval.start, interval.end))
    for job in _jobs(plan)[:9]:
        counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
        for record in _happy_records(
            copy / plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        ):
            if _inside(starts, record.chrom, record.pos - 1):
                for variant_type, mode, count in record_increments(record):
                    counts[(variant_type, mode)][COUNT_COLUMNS[count]] += 1
        run_id = plan.run_id(job.sample_id, job.caller, job.coverage, job.seed)
        for (variant_type, mode), counted in counts.items():
            row = whole[(run_id, job.caller, variant_type, mode)].accuracy
            assert (row.truth_tp, row.fn, row.fp) == (
                counted["TRUTH.TP"], counted["TRUTH.FN"], counted["QUERY.FP"]
            )
    # Published as a dataset of its own, never among the draws.
    sidecar = json.loads((detail / "census_cells.metadata.json").read_text())
    assert len(sidecar["dataset"]["files"]) == RUNS
    assert {e["region_draw"] for e in sidecar["dataset"]["files"]} == {"toy_draws/census"}
    assert sidecar["census"]["sha256"] == region_sha256(detail / "census_regions.parquet")
    assert sidecar["census"]["clipped"] is False
    assert not (detail / "accuracy_cells" / "census").exists()
    # The spread table has the census, and whether each interval covers it;
    # the census table is one of its inputs.
    rows = load_spread_rows(detail / "detail_draw_spread.tsv")
    with_census = [r for r in rows if r["census"] != ""]
    assert len(with_census) > len(rows) / 2
    flags = Counter(r["census_covered"] for r in with_census if r["ci_low"] != "")
    assert flags["true"] > 0 and set(flags) <= {"true", "false"}
    spread_sidecar = json.loads((detail / "detail_draw_spread.tsv.metadata.json").read_text())
    assert any(path.endswith("accuracy_detail_census.tsv") for path in spread_sidecar["inputs"])

    # A second sitting builds nothing of the census.
    assert run_study(copy) == 0
    output = capsys.readouterr().out
    assert "REUSE census regions" in output
    assert f"DETAIL CENSUS {RUNS} run draws reused, 0 to build" in output
    assert "REUSE accuracy detail census" in output
    assert "REUSE detail draw spread" in output

    # The census table made again: the spread table, its input, too.
    table = detail / "accuracy_detail_census.tsv"
    os.utime(table, ns=(table.stat().st_atime_ns, table.stat().st_mtime_ns + 10**9))
    assert run_study(copy) == 0
    output = capsys.readouterr().out
    assert "REUSE accuracy detail estimates" in output
    assert "BUILD detail draw spread" in output

    # The offline interval check, from this census.
    entry = sidecar["dataset"]["files"][0]
    report = copy / "check" / "interval_check.tsv"
    assert _interval_check(copy, entry, report, "--draws", "5", "--metric", "recall") == 0
    lines = report.read_text().splitlines()
    header = lines[0].split("\t")
    found = [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]
    assert {r["metric"] for r in found} == {"recall"}
    assert {r["sampling_stratum"] for r in found} == {"*", "hp", "tr", "rest"}
    assert {(r["run_id"], r["caller"], r["sample_id"], r["draw_set"]) for r in found} == {
        (entry["run_id"], entry["caller"], entry["sample_id"], "toy_draws")
    }
    assert {(r["design"], r["bootstrap_replicates"], r["schema_version"]) for r in found} == {
        ("tiles=6;hp=3;tr=3", str(BOOTSTRAP_REPLICATES), "detail-interval-check-v1")
    }
    assert all(0 <= int(r["covered"]) <= int(r["draws"]) <= 5 for r in found)
    check_sidecar = json.loads(Path(f"{report}.metadata.json").read_text())
    assert check_sidecar["parameters"]["design_seeds"] == {"first": 100000, "count": 5}
    assert check_sidecar["parameters"]["bootstrap"]["replicates"] == BOOTSTRAP_REPLICATES
    assert "estimates_sidecar" in check_sidecar["parameters"]["settings_source"]
    first = report.read_bytes()
    assert _interval_check(copy, entry, report, "--draws", "5", "--metric", "recall") == 0
    assert report.read_bytes() == first
    # From the run config, with an override it records.
    assert _interval_check(
        copy, entry, report, "--draws", "2", "--run-config", "coverage_benchmark.yaml",
        "--replicates", "150",
    ) == 0
    check_sidecar = json.loads(Path(f"{report}.metadata.json").read_text())
    assert check_sidecar["parameters"]["settings_source"]["overrides"] == {"replicates": 150}
    # Without the estimates' sidecar or a run config: refused, no defaults.
    estimates_sidecar = detail / "accuracy_detail_estimates.tsv.metadata.json"
    saved = estimates_sidecar.read_text()
    estimates_sidecar.unlink()
    capsys.readouterr()
    assert _interval_check(copy, entry, report, "--draws", "2") != 0
    assert "DETAIL_INTERVAL_CHECK_INVALID" in capsys.readouterr().err
    estimates_sidecar.write_text(saved)

    # Not asked for any more: every output and cache of it goes.
    _edit_config(copy, lambda mapping: mapping["regions"].update(detail_census=False))
    assert run_study(copy) == 0
    for name in ("accuracy_detail_census.tsv", "census_cells", "census_cells.metadata.json",
                 "census_regions.parquet"):
        assert not (detail / name).exists(), name
    assert not [path for path in _caches(copy) if "census" in path.parts]
    rows = load_spread_rows(detail / "detail_draw_spread.tsv")
    assert {r["census"] for r in rows} == {""}


def _interval_check(root: Path, entry: dict, report: Path, *arguments: str) -> int:
    from snp_pipeline.benchmark import detail_interval_check

    with _InStudy(root):
        return detail_interval_check.main(
            [
                "--draw-set", str(DRAW_SET),
                "--detail-dir", str(DETAIL_TABLES),
                "--caller", entry["caller"],
                "--run-id", entry["run_id"],
                "--first-seed", "100000",
                "--output", str(report),
                *arguments,
            ]
        )


def test_the_census_follows_the_calling_regions_and_is_refused_by_the_check_when_clipped(
    study_copy, capsys
) -> None:
    copy, _ = study_copy
    _with_census(copy)
    assert run_study(copy) == 0
    detail = copy / DETAIL_TABLES
    whole = {
        (r.accuracy.run_id, r.scope, r.sampling_stratum): r.domain_bases
        for r in load_accuracy_detail_tsv(detail / "accuracy_detail_census.tsv")
    }
    for sample in SAMPLES:
        bed = copy / "src" / f"{sample}.bed"
        lines = bed.read_text(encoding="utf-8").splitlines(keepends=True)
        bed.write_text("".join(line for line in lines if line.startswith("ctgA\t")), encoding="utf-8")
    calling = write_text(copy / "src" / "calling.bed", "ctgA\t0\t5000\n")
    machine = copy / "machine.yaml"
    machine.write_text(
        machine.read_text(encoding="utf-8") + "intervals:\n  ctga_calling: ${source}/calling.bed\n",
        encoding="utf-8",
    )
    _edit_config(copy, lambda mapping: mapping["regions"].update(calling="ctga_calling"))
    plan = _plan(copy)
    write_regions_records(copy, plan, _jobs(plan))
    capsys.readouterr()

    assert run_study(copy) == 0

    output = capsys.readouterr().out
    assert "BUILD census regions" in output
    assert f"DETAIL CENSUS 0 run draws reused, {RUNS} to build" in output
    frame = [i for i in load_bed(copy / "data" / "frame.bed") if i.chrom == "ctgA"]
    clipped = load_accuracy_detail_tsv(detail / "accuracy_detail_census.tsv")
    assert {r.domain_bases for r in clipped if r.scope == "frame"} == {
        sum(min(i.end, 5000) - i.start for i in frame if i.start < 5000)
    }
    assert any(
        r.domain_bases < whole[(r.accuracy.run_id, r.scope, r.sampling_stratum)]
        for r in clipped
    )
    sidecar = json.loads((detail / "census_cells.metadata.json").read_text())
    assert sidecar["census"]["clipped"] is True
    assert sidecar["census"]["calling_sha256"] == region_sha256(calling)
    entry = sidecar["dataset"]["files"][0]
    capsys.readouterr()
    assert _interval_check(copy, entry, copy / "check.tsv", "--draws", "2") != 0
    error = capsys.readouterr().err
    assert "DETAIL_INTERVAL_CHECK_INVALID" in error and "clipped to calling regions" in error


def test_a_census_dataset_not_as_its_sidecar_says_is_refused(study_copy, capsys) -> None:
    from snp_pipeline.benchmark.detail_census import census_cells_file, open_census_cells_dataset
    from snp_pipeline.errors import InputValidationError

    copy, _ = study_copy
    _with_census(copy)
    assert run_study(copy) == 0
    detail = copy / DETAIL_TABLES
    sidecar = detail / "census_cells.metadata.json"
    saved = sidecar.read_text(encoding="utf-8")
    entry = json.loads(saved)["dataset"]["files"][0]
    assert open_census_cells_dataset(detail).count_rows() > 0
    path, found = census_cells_file(detail, caller=entry["caller"], run_id=entry["run_id"])
    assert found == entry and path.is_file()

    def refused(call, why: str, code: str) -> None:
        with pytest.raises(InputValidationError) as raised:
            call()
        assert raised.value.code == code
        assert why in str(raised.value)

    refused(
        lambda: census_cells_file(detail, caller=entry["caller"], run_id="no_such_run"),
        "not one",
        "CENSUS_CELLS_DATASET_MISSING",
    )
    record = json.loads(saved)
    record["dataset"]["schema_version"] = "another-v9"
    sidecar.write_text(json.dumps(record), encoding="utf-8")
    refused(lambda: open_census_cells_dataset(detail), "another-v9", "CENSUS_CELLS_DATASET_INVALID")
    sidecar.write_text(saved, encoding="utf-8")
    path.unlink()
    path.write_bytes(b"not parquet")
    refused(
        lambda: census_cells_file(detail, caller=entry["caller"], run_id=entry["run_id"]),
        "is not the file its dataset's sidecar records",
        "CENSUS_CELLS_DATASET_INVALID",
    )
    sidecar.unlink()
    refused(
        lambda: open_census_cells_dataset(detail),
        "there is no census_cells.metadata.json",
        "CENSUS_CELLS_DATASET_MISSING",
    )


def test_two_runs_published_at_one_census_place_are_refused(
    study_copy, monkeypatch, capsys
) -> None:
    from snp_pipeline.benchmark import detail_builds

    copy, _ = study_copy
    _with_census(copy)
    real = detail_builds.draw_dataset_file
    monkeypatch.setattr(
        detail_builds,
        "draw_dataset_file",
        lambda unit, run: dataclasses.replace(real(unit, run), name="same.parquet")
        if unit.draw_key == "census"
        else real(unit, run),
    )
    capsys.readouterr()

    assert run_study(copy, "--skip-quality") != 0

    error = capsys.readouterr().err
    assert "CENSUS_CELLS_DATASET_FILE_CLASH" in error
    # The estimates were made before the census failed.
    assert (copy / DETAIL_TABLES / "accuracy_detail_estimates.tsv").is_file()


def test_a_census_dataset_that_must_be_copied_is_refused_when_it_does_not_fit(
    study_copy, monkeypatch, capsys
) -> None:
    from snp_pipeline import tables_io

    copy, _ = study_copy
    _with_census(copy)
    monkeypatch.setattr(tables_io, "_link", lambda source, target: False)
    real = shutil.disk_usage
    monkeypatch.setattr(
        shutil,
        "disk_usage",
        lambda path: real(path)._replace(free=0) if "census_cells" in str(path) else real(path),
    )
    capsys.readouterr()

    assert run_study(copy, "--skip-quality") != 0

    assert "CENSUS_CELLS_DISK_SPACE_INSUFFICIENT" in capsys.readouterr().err


def _tiles(root: Path, seed: int) -> list[BedInterval]:
    return load_bed(root / "data" / "draws" / f"toy_draws.tiles.seed{seed}.n6.bed")


def test_per_draw_quality_rows_are_the_fragment_s_rows_inside_each_draw(detail_study) -> None:
    root, plan = detail_study
    dataset = open_quality_detail_dataset(root / DETAIL_TABLES)
    table = dataset.to_table().to_pylist()
    by_file: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in table:
        by_file[(row["region_draw"], row["run_id"], row["caller"])].append(row)
    browse = boosted = 0
    for seed in SEEDS:
        label = f"toy_draws/d{seed}"
        rows = _inclusion(root, seed)
        tiles = _tiles(root, seed)
        for job in _jobs(plan):
            confident = load_bed(root / plan.confident_bed(job.sample_id))
            browsable = intersect_intervals(tiles, confident)
            expected = []
            for fragment_row in fragment_rows(
                root / plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed)
            ):
                fields = dict(zip(QualityRecord.FIELDNAMES, fragment_row.fields))
                base = int(fields["pos"]) - 1
                cell = _cell_of(rows, fields["chrom"], base)
                in_tile = any(
                    i.chrom == fields["chrom"] and i.start <= base < i.end for i in browsable
                )
                if cell is None and not in_tile:
                    continue
                expected.append((fragment_row.fields, cell))
            run_id = plan.run_id(job.sample_id, job.caller, job.coverage, job.seed)
            got = by_file[(label, run_id, job.caller)]
            assert len(got) == len(expected), (label, run_id, job.caller)
            for row, (fields, cell) in zip(got, expected, strict=True):
                assert [str(row[name]) for name in QualityRecord.FIELDNAMES] == fields
                assert row["sample_id"] == job.sample_id
                if cell is None:
                    browse += 1
                    assert row["in_frame"] is False
                    assert row["sampling_stratum"] is None
                    assert row["inclusion_probability"] is None
                    assert row["in_tiles"] is True and row["in_booster"] is False
                    assert row["tile_start"] == int(row["pos"] - 1) // WINDOW * WINDOW
                else:
                    assert row["in_frame"] is True
                    assert row["sampling_stratum"] == cell.stratum
                    assert row["in_tiles"] == cell.in_tiles
                    assert row["in_booster"] == cell.in_booster
                    assert row["inclusion_probability"] == float(cell.probability)
                    assert row["tile_start"] == cell.tile_start
                    boosted += cell.in_booster and not cell.in_tiles
    assert browse > 0
    assert boosted > 0


def test_the_quality_dataset_selects_by_draw_caller_and_sample(detail_study) -> None:
    root, _plan_ = detail_study
    detail = root / DETAIL_TABLES
    every = open_quality_detail_dataset(detail).to_table().to_pylist()

    chosen = open_quality_detail_dataset(
        detail, region_draws=["toy_draws/d44"], callers=["freebayes", "toy_caller"], samples=["S2"]
    ).to_table().to_pylist()

    assert chosen
    assert chosen == [
        row
        for row in every
        if row["region_draw"] == "toy_draws/d44"
        and row["caller"] in {"freebayes", "toy_caller"}
        and row["sample_id"] == "S2"
    ]
    assert open_quality_detail_dataset(detail, samples=["nobody"]).to_table().num_rows == 0


# -- sidecars and the run summary -------------------------------------------------------


def test_the_tier_2_sidecars_carry_every_sha256(detail_study) -> None:
    root, plan = detail_study
    detail = root / DETAIL_TABLES
    for sidecar in (
        detail / "accuracy_detail.tsv.metadata.json",
        detail / "quality.metadata.json",
        detail / "accuracy_cells.metadata.json",
    ):
        record = json.loads(sidecar.read_text(encoding="utf-8"))
        regions = record["regions"]
        assert regions["calling"] is None
        assert regions["detail"]["draw_set"]["sha256"] == region_sha256(root / DRAW_SET)
        for sample in SAMPLES:
            assert regions["confident"][sample]["sha256"] == region_sha256(
                root / plan.confident_bed(sample)
            )
        for seed in SEEDS:
            draw = regions["detail"]["draws"][f"d{seed}"]
            assert draw["label"] == f"toy_draws/d{seed}"
            assert draw["inclusion"]["sha256"] == region_sha256(
                root / "data" / "draws" / f"toy_draws.d{seed}.inclusion.tsv"
            )
            assert draw["tiles"]["sha256"] == region_sha256(
                root / "data" / "draws" / f"toy_draws.tiles.seed{seed}.n6.bed"
            )
            assert set(draw["cells"]) == {"hp", "tr"}
            for sample in SAMPLES:
                regions_file = detail / "regions" / f"d{seed}" / f"{sample}.tsv"
                assert draw["regions"][sample]["sha256"] == region_sha256(regions_file)
        assert regions["detail"]["frame"]["beds"][0]["sha256"] == region_sha256(
            root / "data" / "frame.bed"
        )
        assert record["run_config"] == {"path": "coverage_benchmark.yaml"}
        runs = record["parameters"]["runs"]
        assert len(runs) == RUNS
        assert set(runs[0]) == {
            "caller", "coverage", "family_role", "replicate", "run_id", "sample_id", "seed"
        }
        sources = record["sources"]
        assert len(sources) == RUNS * len(SEEDS)
        key = "fragment" if sidecar.name.startswith("quality") else "happy_vcf"
        for source in sources.values():
            path = root / source[key]["path"]
            assert source[key]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
            assert len(source["regions"]["sha256"]) == 64
    dataset = json.loads((detail / "quality.metadata.json").read_text(encoding="utf-8"))["dataset"]
    assert dataset["schema_version"] == "quality-detail-parquet-v1"
    assert dataset["partitioning"] == ["region_draw", "caller", "sample_id"]
    assert dataset["files"][0]["path"].startswith("d42/")
    assert dataset["files"][0]["region_draw"] == "toy_draws/d42"


def test_every_hap_py_run_s_cache_is_named_by_its_regions(detail_study) -> None:
    root, plan = detail_study
    job = ("S1", "gatk", 5.0, 1)
    with _InStudy(root):
        regions_sha256 = region_sha256(DETAIL_TABLES / "regions" / "d43" / "S1.tsv")
        path = plan.detail_fragment_path(*job, "toy_draws/d43", "accuracy", regions_sha256)
    assert path.name == f"gatk.{regions_sha256[:12]}.parquet"
    assert (root / path).is_file()


def test_the_run_summary_says_whether_tier_2_was_built(detail_study, study_copy) -> None:
    root, _plan_ = detail_study
    summary = json.loads((root / TABLES / "coverage_benchmark_run_summary.json").read_text())
    assert summary["detail"] == {
        "status": "built",
        "draw_set": {
            "name": "toy_draws",
            "path": DRAW_SET.as_posix(),
            "sha256": region_sha256(root / DRAW_SET),
        },
    }
    copy, _ = study_copy

    assert run_study(copy, "--skip-detail") == 0

    summary = json.loads((copy / TABLES / "coverage_benchmark_run_summary.json").read_text())
    assert summary["detail"] == {
        "status": "skipped",
        "draw_set": {"name": "toy_draws", "path": DRAW_SET.as_posix()},
    }


# -- refusals ---------------------------------------------------------------------------


def test_force_over_the_whole_matrix_with_a_detail_set_is_refused(detail_study, capsys) -> None:
    root, _plan_ = detail_study

    code = _main(root, "--force")

    assert code != 0
    assert "HAPPY_FORCE_WITH_DETAIL_REFUSED" in capsys.readouterr().err


def test_force_narrowed_or_without_hap_py_is_allowed(study_copy, monkeypatch) -> None:
    copy, _ = study_copy
    forced = []
    monkeypatch.setattr(
        _runner(),
        "run_happy_jobs",
        lambda **kwargs: forced.append((kwargs["samples"], kwargs["force"])),
    )

    assert _main(copy, "--force", "--skip-happy") == 0
    assert forced == []
    assert _main(copy, "--force", "--sample", "S2", "--skip-sdf", "--sdf-dir", "sdf") == 0
    assert forced == [(("S2",), True)]


@pytest.mark.parametrize("lost", ["vcf.gz", "vcf.gz.tbi"])
def test_a_run_without_hap_py_s_vcf_stops_tier_2_before_anything(
    study_copy, capsys, lost
) -> None:
    copy, plan = study_copy
    vcf = copy / plan.happy_vcf("S2", "toy_caller", 10.0, 1)
    Path(f"{vcf}.tbi" if lost.endswith("tbi") else vcf).unlink()
    shutil.rmtree(copy / DETAIL_TABLES)
    capsys.readouterr()

    code = run_study(copy)

    error = capsys.readouterr().err
    assert code != 0
    assert "HAPPY_VCF_MISSING" in error
    assert "S2/toy_caller/10x/seed1" in error
    assert not (copy / DETAIL_TABLES).exists()


@pytest.mark.parametrize(
    ("change", "code"),
    [("unrecorded", "HAPPY_REGIONS_UNRECORDED"), ("other_bed", "HAPPY_REGIONS_MISMATCH")],
)
def test_a_hap_py_run_not_known_to_be_over_the_confident_bed_is_refused(
    study_copy, capsys, change, code
) -> None:
    copy, plan = study_copy
    record = happy_regions_record_path(copy / plan.happy_prefix("S3", "gatk", 5.0, 2))
    if change == "unrecorded":
        record.unlink()
    else:
        write_happy_regions_record(
            record, happy_regions_record(Path("other.bed"), regions_sha256="0" * 64)
        )
    shutil.rmtree(copy / DETAIL_TABLES)
    capsys.readouterr()

    exit_code = run_study(copy)

    error = capsys.readouterr().err
    assert exit_code != 0
    assert code in error
    assert "S3/gatk/5x/seed2" in error
    assert not (copy / DETAIL_TABLES).exists()
    # The quality tables alone need no hap.py record.
    assert run_study(copy, "--skip-accuracy") == 0
    assert (copy / DETAIL_TABLES / "quality.metadata.json").is_file()


def test_a_v2_config_leaving_storage_out_does_not_convert_a_tsv_directory(
    study_copy, capsys
) -> None:
    copy, _ = study_copy
    _edit_config(copy, lambda mapping: mapping["outputs"].pop("quality_storage"))
    capsys.readouterr()

    assert run_study(copy) != 0
    assert "QUALITY_STORAGE_IMPLICIT_SWITCH_REFUSED" in capsys.readouterr().err
    assert (copy / TABLES / "quality.tsv").is_file()
    # A sitting that builds no quality table converts nothing.
    assert run_study(copy, "--skip-quality") == 0
    _edit_config(copy, lambda mapping: mapping["outputs"].update(quality_storage="parquet"))
    assert run_study(copy) == 0
    assert not (copy / TABLES / "quality.tsv").exists()


# -- incremental ------------------------------------------------------------------------


class _Builds:
    """The tier-2 caches each sitting builds, by kind and draw label, spied on
    the runner's two writers."""

    def __init__(self, runner, monkeypatch) -> None:
        self.built: list[tuple[str, str, str]] = []
        for kind, name in (("quality", "write_quality_detail"), ("accuracy", "write_accuracy_cells")):
            monkeypatch.setattr(runner, name, self._spy(kind, getattr(runner, name)))

    def _spy(self, kind, real):
        def spying(source, targets, **kwargs):
            self.built += [(kind, target.region_draw, str(target.output)) for target in targets]
            return real(source, targets, **kwargs)

        return spying

    def take(self) -> list[tuple[str, str, str]]:
        built, self.built = self.built, []
        return built


def _counts(built) -> tuple[int, int]:
    return (
        sum(1 for entry in built if entry[0] == "accuracy"),
        sum(1 for entry in built if entry[0] == "quality"),
    )


def test_tier_2_rebuilds_exactly_what_changed(study_copy, monkeypatch, capsys) -> None:
    copy, plan = study_copy
    builds = _Builds(_runner(), monkeypatch)
    table = copy / DETAIL_TABLES / "accuracy_detail.tsv"
    sidecar = copy / DETAIL_TABLES / "quality.metadata.json"
    before = (table.stat().st_mtime_ns, sidecar.stat().st_mtime_ns)
    capsys.readouterr()

    # A sitting over an unchanged study builds nothing of tier 2.
    assert run_study(copy) == 0
    output = capsys.readouterr().out
    assert builds.take() == []
    assert "DETAIL ACCURACY 135 run draws reused, 0 to build" in output
    assert "DETAIL QUALITY 135 run draws reused, 0 to build" in output
    assert "DETAIL ESTIMATES 135 run draws reused, 0 to build" in output
    assert "REUSE accuracy detail estimates" in output
    assert "REUSE detail draw spread" in output
    assert (table.stat().st_mtime_ns, sidecar.stat().st_mtime_ns) == before

    # One run's hap.py VCF is made again, and one run's quality fragment
    # changes: only their three draws are built again.
    vcf = copy / plan.happy_vcf("S2", "freebayes", 10.0, 1)
    os.utime(vcf, ns=(vcf.stat().st_atime_ns, vcf.stat().st_mtime_ns + 10**9))
    fragment = copy / plan.quality_cache_path("S1", "gatk", 5.0, 2)
    os.utime(fragment, ns=(fragment.stat().st_atime_ns, fragment.stat().st_mtime_ns + 10**9))
    assert run_study(copy) == 0
    built = builds.take()
    labels = sorted(f"toy_draws/d{seed}" for seed in SEEDS)
    assert sorted(label for kind, label, _ in built if kind == "accuracy") == labels
    assert sorted(label for kind, label, _ in built if kind == "quality") == labels
    assert all("/S2/freebayes." in path for kind, _, path in built if kind == "accuracy")
    assert all("/S1/gatk." in path for kind, _, path in built if kind == "quality")
    assert table.stat().st_mtime_ns != before[0]

    # --force-accuracy and --force-quality rebuild every cache of their kind.
    capsys.readouterr()
    assert run_study(copy, "--force-accuracy") == 0
    assert _counts(builds.take()) == (135, 0)
    assert "DETAIL ESTIMATES 0 run draws reused, 135 to build" in capsys.readouterr().out
    assert run_study(copy, "--force-quality") == 0
    assert _counts(builds.take()) == (0, 135)

    # Another bootstrap seed: the estimates alone are made again.
    estimates = copy / DETAIL_TABLES / "accuracy_detail_estimates.tsv"
    first = load_estimates_tsv(estimates)
    _edit_config(
        copy, lambda mapping: mapping["regions"]["detail_bootstrap"].update(seed=7)
    )
    capsys.readouterr()
    assert run_study(copy) == 0
    assert builds.take() == []
    assert "DETAIL ESTIMATES 0 run draws reused, 135 to build" in capsys.readouterr().out
    second = load_estimates_tsv(estimates)
    assert [r.estimate for r in second] == [r.estimate for r in first]
    assert [r.ci_low for r in second] != [r.ci_low for r in first]

    # A new detail_stratum relabels every row; no cache is built again.
    _edit_config(copy, lambda mapping: mapping["regions"].update(detail_stratum="TOY_DRAWS_B"))
    assert run_study(copy) == 0
    assert builds.take() == []
    assert {r.accuracy.region_stratum for r in load_accuracy_detail_tsv(table)} == {"TOY_DRAWS_B"}

    # Trio roles swapped: every row carries its new role.
    _edit_config(
        copy, lambda mapping: mapping.update(trio={"child": "S2", "father": "S1", "mother": "S3"})
    )
    assert run_study(copy) == 0
    assert builds.take() == []
    roles = {(r.accuracy.sample_id, r.accuracy.family_role) for r in load_accuracy_detail_tsv(table)}
    assert roles == {("S1", "father"), ("S2", "child"), ("S3", "mother")}

    # A table whose sidecar names another run config is not reused.
    manifest = Path(f"{table}.metadata.json")
    record = json.loads(manifest.read_text(encoding="utf-8"))
    record["run_config"] = {"path": "other_config.yaml"}
    manifest.write_text(json.dumps(record), encoding="utf-8")
    capsys.readouterr()
    assert run_study(copy) == 0
    assert "BUILD accuracy detail table" in capsys.readouterr().out
    assert builds.take() == []

    # Draw d43's inclusion repinned with another π: d43's caches, and only
    # they, are built again -- and the estimates refuse a π that is not the
    # one its design's fractions give.
    inclusion = copy / "data" / "draws" / "toy_draws.d43.inclusion.tsv"
    saved = {path: path.read_bytes() for path in (inclusion, copy / DRAW_SET)}
    header, *lines = inclusion.read_text(encoding="utf-8").splitlines(keepends=True)
    changed = []
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        fields[7] = "0.75"
        changed.append("\t".join(fields) + "\n")
    inclusion.write_text(header + "".join(changed), encoding="utf-8")
    def repinned(record):
        draw = record["draws"]["d43"]
        draw["inclusion"].update(sha256=region_sha256(inclusion))
        draw["inclusion_probability"] = {key: 0.75 for key in draw["inclusion_probability"]}

    repin(copy / DRAW_SET, repinned)
    capsys.readouterr()
    assert run_study(copy) != 0
    assert "ACCURACY_ESTIMATES_DESIGN_MISMATCH" in capsys.readouterr().err
    built = builds.take()
    assert {label for _kind, label, _ in built} == {"toy_draws/d43"}
    assert _counts(built) == (RUNS, 0)
    assert run_study(copy, "--skip-accuracy") == 0
    assert _counts(builds.take()) == (0, RUNS)
    assert {
        row["inclusion_probability"]
        for row in open_quality_detail_dataset(copy / DETAIL_TABLES, region_draws=["toy_draws/d43"])
        .to_table()
        .to_pylist()
        if row["in_frame"]
    } == {0.75}
    # Restored: the caches of its old regions, kept, serve again.
    for path, data in saved.items():
        path.write_bytes(data)
    assert run_study(copy) == 0
    assert {label for _kind, label, _ in builds.take()} <= {"toy_draws/d43"}

    # The record alone redrawn -- a booster of another size, its π with it --
    # over the same regions: the cell counts stay, the estimates are made
    # again and refuse cells drawn with another π.
    def resized(record):
        draw = record["draws"]["d43"]
        draw["cells"]["hp"]["cells"] = 2
        population = record["strata"]["hp"]["population_cells"]
        f0 = draw["tiles"]["tiles"] / record["frame"]["eligible_tiles"]
        draw["inclusion_probability"]["hp"] = 1 - (1 - f0) * (1 - 2 / population)

    repin(copy / DRAW_SET, resized)
    capsys.readouterr()
    assert run_study(copy, "--skip-quality") != 0
    output = capsys.readouterr()
    assert "DETAIL ACCURACY 135 run draws reused, 0 to build" in output.out
    assert f"DETAIL ESTIMATES {2 * RUNS} run draws reused, {RUNS} to build" in output.out
    assert "ACCURACY_ESTIMATES_DESIGN_MISMATCH" in output.err
    assert "is not its stratum's in the draw set" in output.err
    assert builds.take() == []
    (copy / DRAW_SET).write_bytes(saved[copy / DRAW_SET])
    assert run_study(copy) == 0
    builds.take()

    # One sample's confident BED loses a base of a browse segment, outside
    # the frame: its hap.py runs, made with the old BED, are refused until
    # made again; then only that sample's caches are built again -- the
    # quality ones from its new fragments, the accuracy ones of the draws
    # whose regions for it changed.
    regions = {
        seed: (copy / DETAIL_TABLES / "regions" / f"d{seed}" / "S2.tsv").read_bytes()
        for seed in SEEDS
    }
    browse = next(
        line.split("\t")
        for line in regions[42].decode().splitlines()[1:]
        if line.endswith("\tfalse")
    )
    bed = copy / "src" / "S2.bed"
    cut = BedInterval(browse[0], int(browse[1]), int(browse[1]) + 1)
    order = {name: number for number, name in enumerate(CONTIG_LENGTHS)}
    kept = sorted(subtract_intervals(load_bed(bed), [cut]), key=lambda i: (order[i.chrom], i.start))
    bed.write_text("".join(f"{i.chrom}\t{i.start}\t{i.end}\n" for i in kept), encoding="utf-8")
    capsys.readouterr()
    assert run_study(copy) != 0
    assert "HAPPY_REGIONS_MISMATCH" in capsys.readouterr().err
    builds.take()
    write_regions_records(copy, plan, [job for job in _jobs(plan) if job.sample_id == "S2"])
    assert run_study(copy) == 0
    built = builds.take()
    changed_draws = [
        seed
        for seed in SEEDS
        if (copy / DETAIL_TABLES / "regions" / f"d{seed}" / "S2.tsv").read_bytes() != regions[seed]
    ]
    assert 42 in changed_draws
    assert _counts(built) == (15 * len(changed_draws), RUNS)
    assert all("/S2/" in path for _kind, _label, path in built)


def test_a_parquet_study_s_draws_hold_the_rows_a_tsv_study_s_do(
    detail_study, tmp_path_factory
) -> None:
    """outputs.quality_storage changes how the fragments are kept, not a row of
    the per-draw tables, which are Parquet either way; and a run config that
    then names no draw set drops every tier-2 table and cache."""
    root, _plan_ = detail_study
    fresh = tmp_path_factory.mktemp("parquet_study")
    write_detail_study(fresh, quality_storage="parquet")
    assert run_study(fresh) == 0
    assert not (fresh / TABLES / "quality.tsv").exists()

    def rows(base: Path) -> list[dict]:
        return open_quality_detail_dataset(base / DETAIL_TABLES).to_table().to_pylist()

    assert rows(fresh) == rows(root)
    # The estimates too: the bootstrap is deterministic for a seed.
    for name in ("accuracy_detail.tsv", "accuracy_detail_estimates.tsv", "detail_draw_spread.tsv"):
        table = (fresh / DETAIL_TABLES / name).read_bytes()
        assert table == (root / DETAIL_TABLES / name).read_bytes(), name
    caches = _caches(fresh)
    assert len(caches) == 3 * RUNS * len(SEEDS)

    def drop(mapping):
        mapping["regions"]["detail"] = None
        mapping["regions"]["detail_stratum"] = None
        mapping["regions"].pop("detail_bootstrap")

    _edit_config(fresh, drop)
    assert run_study(fresh, "--skip-quality") == 0

    assert not (fresh / TABLES / "detail").exists()
    assert _caches(fresh) == []


# -- what a run config no longer names --------------------------------------------------


def _caches(root: Path) -> list[Path]:
    """Every tier-2 cache under the study's results root."""
    return sorted(
        path.relative_to(root)
        for path in (root / "out").rglob("*.parquet")
        if "detail" in path.relative_to(root / "out").parts[:-4]
        and "tables" not in path.relative_to(root / "out").parts
    )


def test_a_renamed_draw_set_leaves_only_its_own_tables_and_caches(study_copy) -> None:
    copy, _ = study_copy
    record = yaml.safe_load((copy / DRAW_SET).read_text(encoding="utf-8"))
    record["name"] = "toy_draws_b"
    for draw in record["draws"].values():
        draw["label"] = draw["label"].replace("toy_draws/", "toy_draws_b/")
    renamed = copy / "config" / "region_draws" / "toy_draws_b.yaml"
    renamed.write_text(yaml.safe_dump(record, sort_keys=False), encoding="utf-8")
    _edit_config(
        copy,
        lambda mapping: mapping["regions"].update(detail="config/region_draws/toy_draws_b.yaml"),
    )
    tier_1 = sorted((copy / "out").rglob("quality/*/*.tsv"))
    assert tier_1

    assert run_study(copy) == 0

    assert sorted(p.name for p in (copy / TABLES / "detail").iterdir()) == ["toy_draws_b"]
    caches = _caches(copy)
    assert len(caches) == 3 * RUNS * len(SEEDS)
    assert all("toy_draws_b" in path.parts for path in caches)
    assert sorted((copy / "out").rglob("quality/*/*.tsv")) == tier_1


def test_a_dropped_draw_leaves_nothing_of_it(study_copy) -> None:
    copy, _ = study_copy
    # A killed build's scratch beside a kept cache is swept too.
    kept = next(path for path in _caches(copy) if "d42" in path.parts and "quality" in path.parts)
    scratch = copy / kept.parent / f".{kept.name}.abc123"
    scratch.write_text("partial", encoding="utf-8")
    repin(copy / DRAW_SET, lambda record: record["draws"].pop("d44"))

    assert run_study(copy) == 0

    detail = copy / DETAIL_TABLES
    assert sorted(p.name for p in (detail / "regions").iterdir()) == ["d42", "d43"]
    for name in ("quality", "accuracy_cells"):
        assert sorted(p.name for p in (detail / name).iterdir()) == ["d42", "d43"]
    caches = _caches(copy)
    assert len(caches) == 3 * RUNS * 2
    assert not [path for path in caches if "d44" in path.parts]
    assert not scratch.exists()
    rows = load_accuracy_detail_tsv(detail / "accuracy_detail.tsv")
    assert {r.region_draw for r in rows} == {"toy_draws/d42", "toy_draws/d43"}


# -- invocations ------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("arguments", "calls"),
    [
        (("--skip-happy",), 1),
        (("--skip-happy", "--skip-detail"), 0),
        (("--skip-happy", "--skip-accuracy", "--skip-quality"), 0),
    ],
)
def test_the_draw_set_is_verified_once_per_invocation_that_builds_tier_2(
    detail_study, monkeypatch, arguments, calls
) -> None:
    from snp_pipeline.benchmark import detail_regions

    root, _plan_ = detail_study
    seen = []
    real = detail_regions.verify_detail

    def counting(*args, **kwargs):
        seen.append(args[0])
        return real(*args, **kwargs)

    monkeypatch.setattr(detail_regions, "verify_detail", counting)

    assert _main(root, *arguments) == 0

    assert len(seen) == calls


def test_a_draw_set_beyond_a_sample_s_confident_bed_stops_the_sitting_before_any_work(
    study_copy, capsys
) -> None:
    """Drawn over every sample's confident bases rather than their common
    ones, some cells lie where one sample's hap.py did not count."""
    copy, _ = study_copy
    union = merge_intervals(
        [i for s in SAMPLES for i in load_bed(copy / "src" / f"{s}.bed") if i.chrom in FRAME_CONTIGS]
    )
    order = {name: number for number, name in enumerate(CONTIG_LENGTHS)}
    frame = write_text(
        copy / "data" / "union_frame.bed",
        "".join(
            f"{i.chrom}\t{i.start}\t{i.end}\n"
            for i in sorted(union, key=lambda i: (order[i.chrom], i.start))
        ),
    )
    with _InStudy(copy):
        build_draw_set(
            Path("config/region_draws/wide_draws.yaml"),
            fai=Path("src/ref.fa.fai"),
            frame_bed=frame.relative_to(copy),
            output_dir=Path("data/wide_draws"),
            window_bp=WINDOW,
            seeds=(7,),
            count=4,
            contigs=list(FRAME_CONTIGS),
        )
    config = yaml.safe_load((copy / "coverage_benchmark.yaml").read_text(encoding="utf-8"))
    config["regions"]["detail"] = "config/region_draws/wide_draws.yaml"
    config["outputs"]["tables_directory"] = "study/wide_tables"
    (copy / "wide.yaml").write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    capsys.readouterr()

    code = _main(copy, "--skip-happy", config="wide.yaml")

    error = capsys.readouterr().err
    assert code != 0
    assert "DETAIL_FRAME_OUTSIDE_CONFIDENT" in error
    assert "frame bases outside its confident BED" in error
    assert "build_region_sample.py grid" in error
    assert not (copy / "out" / "study" / "wide_tables").exists()


# -- calling regions ----------------------------------------------------------------------


def test_calling_regions_clip_every_draw_to_them(study_copy) -> None:
    """A chromosome's pilot: confident BEDs on ctgA only, called over
    ``regions.calling`` (ctgA whole), and the study-wide draws read there,
    each cell keeping its π."""
    copy, _ = study_copy
    for sample in SAMPLES:
        bed = copy / "src" / f"{sample}.bed"
        lines = bed.read_text(encoding="utf-8").splitlines(keepends=True)
        bed.write_text("".join(line for line in lines if line.startswith("ctgA\t")), encoding="utf-8")
    calling = write_text(copy / "src" / "calling.bed", "ctgA\t0\t5000\n")
    machine = copy / "machine.yaml"
    machine.write_text(
        machine.read_text(encoding="utf-8") + "intervals:\n  ctga_calling: ${source}/calling.bed\n",
        encoding="utf-8",
    )
    _edit_config(copy, lambda mapping: mapping["regions"].update(calling="ctga_calling"))
    plan = _plan(copy)
    write_regions_records(copy, plan, _jobs(plan))

    assert run_study(copy) == 0

    detail = copy / DETAIL_TABLES
    for name in ("accuracy_detail.tsv.metadata.json", "quality.metadata.json"):
        record = json.loads((detail / name).read_text(encoding="utf-8"))
        assert record["regions"]["calling"]["sha256"] == region_sha256(calling)
    for seed in SEEDS:
        inclusion = [r for r in _inclusion(copy, seed) if r.contig == "ctgA"]
        for sample in SAMPLES:
            lines = (detail / "regions" / f"d{seed}" / f"{sample}.tsv").read_text().splitlines()[1:]
            segments = [line.split("\t") for line in lines]
            assert {fields[0] for fields in segments} <= {"ctgA"}
            domain = [f for f in segments if f[8] == "true"]
            assert [(int(f[1]), int(f[2]), int(f[3]), f[4], f[7]) for f in domain] == [
                (r.start, r.end, r.tile_start, r.stratum, r.probability) for r in inclusion
            ]
    rows = load_accuracy_detail_tsv(detail / "accuracy_detail.tsv")
    d42 = {
        (r.scope, r.sampling_stratum): r.domain_bases
        for r in rows
        if r.region_draw == "toy_draws/d42"
    }
    assert sum(d42[("stratum", s)] for s in ("hp", "tr", "rest")) == sum(
        r.end - r.start for r in _inclusion(copy, 42) if r.contig == "ctgA"
    )


# -- the per-draw datasets ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "opener", "codes"),
    [
        ("quality", open_quality_detail_dataset, "QUALITY_DETAIL_DATASET"),
        ("accuracy_cells", open_accuracy_cells_dataset, "ACCURACY_CELLS_DATASET"),
    ],
)
def test_a_per_draw_dataset_not_as_its_sidecar_says_is_refused(
    study_copy, name, opener, codes
) -> None:
    from snp_pipeline.errors import InputValidationError

    copy, _ = study_copy
    detail = copy / DETAIL_TABLES
    sidecar = detail / f"{name}.metadata.json"
    saved = sidecar.read_text(encoding="utf-8")

    def refused(why: str, code: str) -> None:
        with pytest.raises(InputValidationError) as raised:
            opener(detail)
        assert raised.value.code == code
        assert why in str(raised.value)

    record = json.loads(saved)
    record["dataset"]["partitioning"] = ["caller", "region_draw", "sample_id"]
    sidecar.write_text(json.dumps(record), encoding="utf-8")
    refused("is partitioned by", f"{codes}_INVALID")
    record = json.loads(saved)
    record["dataset"]["schema_version"] = "another-v9"
    sidecar.write_text(json.dumps(record), encoding="utf-8")
    refused("its schema_version is 'another-v9'", f"{codes}_INVALID")
    sidecar.write_text(saved, encoding="utf-8")
    first = detail / name / json.loads(saved)["dataset"]["files"][0]["path"]
    first.unlink()
    first.write_bytes(b"not parquet")
    refused("is not the file its dataset's sidecar records", f"{codes}_INVALID")
    sidecar.unlink()
    refused(f"there is no {name}.metadata.json", f"{codes}_MISSING")


def test_two_runs_published_at_one_place_are_refused(study_copy, monkeypatch, capsys) -> None:
    from snp_pipeline.benchmark import detail_builds

    copy, _ = study_copy
    real = detail_builds.draw_dataset_file
    monkeypatch.setattr(
        detail_builds,
        "draw_dataset_file",
        lambda unit, run: dataclasses.replace(real(unit, run), name="same.parquet"),
    )
    capsys.readouterr()

    assert run_study(copy, "--skip-accuracy") != 0

    assert "QUALITY_DATASET_FILE_CLASH" in capsys.readouterr().err


def test_a_dataset_that_must_be_copied_is_refused_when_it_does_not_fit(
    study_copy, monkeypatch, capsys
) -> None:
    from snp_pipeline import tables_io

    copy, _ = study_copy
    shutil.rmtree(copy / DETAIL_TABLES / "quality")
    monkeypatch.setattr(tables_io, "_link", lambda source, target: False)
    real = shutil.disk_usage
    monkeypatch.setattr(
        shutil,
        "disk_usage",
        lambda path: real(path)._replace(free=0) if "detail" in str(path) else real(path),
    )
    capsys.readouterr()

    assert run_study(copy, "--skip-accuracy") != 0

    error = capsys.readouterr().err
    assert "QUALITY_DISK_SPACE_INSUFFICIENT" in error
    assert "cannot be hard-linked" in error


def test_census_workers_are_counted_at_their_own_memory() -> None:
    runner = _runner()
    budget = runner.resolve_resource_budget(
        jobs=1,
        threads=None,
        threads_per_job=1,
        max_total_threads=None,
        memory_per_job_gb=None,
        max_memory_gb=2.5,
    )
    assert runner.resolve_quality_jobs(2, budget) == 2
    with pytest.raises(SystemExit, match="census memory exceeds"):
        runner.resolve_quality_jobs(2, budget, census=True)
    assert runner.resolve_quality_jobs(1, budget, census=True) == 1


def _thread_environment() -> dict[str, str | None]:
    from snp_pipeline.benchmark.detail_builds import SINGLE_THREAD_ENVIRONMENT

    return {name: os.environ.get(name) for name in SINGLE_THREAD_ENVIRONMENT}


def test_tier_2_workers_start_with_one_thread_for_blas_and_openmp() -> None:
    """Workers are spawned with the numerical libraries' thread variables at
    1; this process's environment is as it was after."""
    from functools import partial

    from snp_pipeline.benchmark.detail_builds import (
        SINGLE_THREAD_ENVIRONMENT,
        single_threaded_workers,
    )
    from snp_pipeline.process_pool import call, ordered_results

    before = _thread_environment()
    with single_threaded_workers():
        assert _thread_environment() == SINGLE_THREAD_ENVIRONMENT
        seen = list(ordered_results(call, [partial(_thread_environment)] * 2, processes=2))
    assert seen == [SINGLE_THREAD_ENVIRONMENT] * 2
    assert _thread_environment() == before
