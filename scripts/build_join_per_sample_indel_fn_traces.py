#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
from snp_pipeline.benchmark.quality import load_normalized_bcf
from snp_pipeline.coverage import coverage_label


MODES = ("join_per_sample", "join_per_sample_no_dust_no_baq")
FN_FIELDS = (
    "run_id",
    "sample_id",
    "mode",
    "coverage",
    "replicate",
    "region_stratum",
    "filter_mode",
    "chrom",
    "pos",
    "ref",
    "alt",
    "truth_qual",
    "truth_indel_count",
    "query_indel_count",
    "reason",
)
PSP_FIELDS = (
    "run_id",
    "sample_id",
    "mode",
    "coverage",
    "replicate",
    "region_stratum",
    "filter_mode",
    "chrom",
    "pos",
    "ref",
    "alt",
    "truth_indel_count",
    "query_indel_count",
    "stage",
    "psp_has_position",
    "psp_depth",
    "psp_has_alt_exact",
    "psp_alt_count",
    "psp_alt_forward",
    "psp_alleles",
)
TRACE_FIELDS = (
    *PSP_FIELDS,
    "raw_has_position",
    "raw_has_exact_alt",
    "raw_exact_alt_gt_has_alt",
    "raw_filters_at_position",
    "raw_gts_at_position",
    "raw_record_count_at_position",
    "trace_stage",
)
SUMMARY_FIELDS = (
    "run_id",
    "sample_id",
    "mode",
    "coverage",
    "replicate",
    "region_stratum",
    "filter_mode",
    "truth_indels",
    "query_indels",
    "fn_indels",
    "absent_from_psp_position",
    "psp_position_without_exact_alt",
    "psp_has_alt_lost_after_psp",
    "median_psp_depth_at_fn",
    "median_psp_alt_count_at_fn",
    "fn_overlap_between_modes",
    "fn_standard_only",
    "fn_no_dust_no_baq_only",
)
TRACE_SUMMARY_FIELDS = (
    "run_id",
    "sample_id",
    "mode",
    "coverage",
    "replicate",
    "region_stratum",
    "filter_mode",
    "fn_indels",
    "absent_from_psp_position",
    "psp_alt_present_not_emitted_in_raw_vcf",
    "psp_alt_present_raw_exact_but_missing_after_normalization",
    "psp_position_without_exact_alt",
)


def seed_from_run_id(run_id: str) -> int | None:
    if "_seed" not in run_id:
        return None
    return int(run_id.rsplit("_seed", 1)[-1])


def run_root(project_root: Path, sample: str, mode: str, coverage: float, run_id: str) -> Path:
    seed = seed_from_run_id(run_id)
    if seed is not None:
        return project_root / f"results/coverage_{coverage_label(coverage)}.seed{seed}/{mode}/{sample}"
    lower = sample.lower()
    if mode == "join_per_sample":
        return project_root / f"results/{lower}_selected_100/join_per_sample/{sample}"
    return project_root / f"results/{lower}_selected_100_no_dust_no_baq/join_per_sample/{sample}"


def truth_bcf(project_root: Path, sample: str, run_id: str) -> Path:
    if run_id.startswith("coverage_"):
        return project_root / f"results/analysis_cache/truth/{sample}.analysis_norm.bcf"
    return project_root / f"results/analysis_cache/selected_100_truth/{sample}.analysis_norm.bcf"


def query_bcf(project_root: Path, sample: str, mode: str, coverage: float, run_id: str) -> Path:
    seed = seed_from_run_id(run_id)
    if seed is not None:
        return (
            project_root
            / f"results/coverage_{coverage_label(coverage)}.seed{seed}/cache/{sample}/{mode}.analysis_norm.bcf"
        )
    return project_root / f"results/analysis_cache/selected_100_query/{sample}/{mode}.analysis_norm.bcf"


def open_vcf(path: Path):
    return gzip.open(path, "rt")


def parse_raw_records(raw_vcf: Path) -> dict[tuple[str, int], list[dict[str, object]]]:
    by_pos: dict[tuple[str, int], list[dict[str, object]]] = defaultdict(list)
    with open_vcf(raw_vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            fmt = fields[8].split(":")
            sample_values = fields[9].split(":")
            fmt_map = dict(zip(fmt, sample_values))
            by_pos[(fields[0], int(fields[1]))].append(
                {
                    "alts": fields[4].split(","),
                    "filter": fields[6],
                    "gt": fmt_map.get("GT", ""),
                }
            )
    return by_pos


def gt_has_alt(gt: str, alt_index: int) -> bool:
    return str(alt_index) in gt.replace("|", "/").split("/") if gt else False


def raw_info(raw_by_pos, chrom: str, pos: int, alt: str) -> dict[str, str]:
    records = raw_by_pos.get((chrom, pos), [])
    has_exact_alt = False
    exact_gt_has_alt = False
    filters = []
    gts = []
    for record in records:
        filters.append(str(record["filter"]))
        gts.append(str(record["gt"]))
        for idx, raw_alt in enumerate(record["alts"], start=1):
            if raw_alt == alt:
                has_exact_alt = True
                exact_gt_has_alt = exact_gt_has_alt or gt_has_alt(str(record["gt"]), idx)
    return {
        "raw_has_position": str(bool(records)),
        "raw_has_exact_alt": str(has_exact_alt),
        "raw_exact_alt_gt_has_alt": str(exact_gt_has_alt),
        "raw_filters_at_position": ";".join(filters),
        "raw_gts_at_position": ";".join(gts),
        "raw_record_count_at_position": str(len(records)),
    }


def parse_psp_dump(
    psp_path: Path,
    *,
    project_root: Path,
    psp_to_pileup_bin: str,
    psp_command_mode: str,
    workspace_root: Path,
    needed_positions: set[tuple[str, int]],
) -> dict[tuple[str, int], dict[str, str]]:
    relative_psp = psp_path.relative_to(project_root)
    workspace_psp = workspace_root / relative_psp
    if psp_command_mode == "direct":
        command = [
            psp_to_pileup_bin,
            "psp-to-pileup",
            "--input",
            str(workspace_psp),
            "--output",
            "-",
        ]
    else:
        command = [
            "podman",
            "exec",
            "snp-pipeline-dev",
            "bash",
            "-lc",
            f"{psp_to_pileup_bin} psp-to-pileup --input {workspace_psp.as_posix()} --output -",
        ]
    records = {}
    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert process.stdout is not None
    for line in process.stdout:
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 7:
            continue
        chrom, pos, _ref_anchor, depth, _bases, _quals, allele_details = fields
        key = (chrom, int(pos))
        if key in needed_positions:
            records[key] = {"depth": depth, "allele_details": allele_details}
            if len(records) == len(needed_positions):
                # Keep draining to let the child exit cleanly; do not break.
                pass
    stderr = process.stderr.read() if process.stderr is not None else ""
    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, command, stderr=stderr)
    return records


def parse_alleles(allele_details: str) -> list[dict[str, str]]:
    alleles = []
    for item in allele_details.split(","):
        parts = item.split(":")
        if len(parts) >= 6:
            alleles.append({"seq": parts[0], "num_obs": parts[1], "fwd": parts[2]})
    return alleles


def write_tsv(path: Path, fieldnames: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows({field: row[field] for field in fieldnames} for row in rows)


def variant_label(variant_type: str) -> str:
    return "snp" if variant_type == "SNP" else "indel"


def truth_count_field(variant_type: str) -> str:
    return f"truth_{variant_label(variant_type)}_count"


def query_count_field(variant_type: str) -> str:
    return f"query_{variant_label(variant_type)}_count"


def build_fieldnames(variant_type: str) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    truth_field = truth_count_field(variant_type)
    query_field = query_count_field(variant_type)
    label = variant_label(variant_type)
    fn_fields = (
        "run_id",
        "sample_id",
        "mode",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        "chrom",
        "pos",
        "ref",
        "alt",
        "truth_qual",
        truth_field,
        query_field,
        "reason",
    )
    psp_fields = (
        "run_id",
        "sample_id",
        "mode",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        "chrom",
        "pos",
        "ref",
        "alt",
        truth_field,
        query_field,
        "stage",
        "psp_has_position",
        "psp_depth",
        "psp_has_alt_exact",
        "psp_alt_count",
        "psp_alt_forward",
        "psp_alleles",
    )
    trace_fields = (
        *psp_fields,
        "raw_has_position",
        "raw_has_exact_alt",
        "raw_exact_alt_gt_has_alt",
        "raw_filters_at_position",
        "raw_gts_at_position",
        "raw_record_count_at_position",
        "trace_stage",
    )
    summary_fields = (
        "run_id",
        "sample_id",
        "mode",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        f"truth_{label}s",
        f"query_{label}s",
        f"fn_{label}s",
        "absent_from_psp_position",
        "psp_position_without_exact_alt",
        "psp_has_alt_lost_after_psp",
        "median_psp_depth_at_fn",
        "median_psp_alt_count_at_fn",
        "fn_overlap_between_modes",
        "fn_standard_only",
        "fn_no_dust_no_baq_only",
    )
    trace_summary_fields = (
        "run_id",
        "sample_id",
        "mode",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        f"fn_{label}s",
        "absent_from_psp_position",
        "psp_alt_present_not_emitted_in_raw_vcf",
        "psp_alt_present_raw_exact_but_missing_after_normalization",
        "psp_position_without_exact_alt",
    )
    return fn_fields, psp_fields, trace_fields, summary_fields, trace_summary_fields


def build_tables(
    *,
    project_root: Path,
    accuracy_path: Path,
    output_prefix: Path,
    psp_to_pileup_bin: str,
    psp_command_mode: str,
    workspace_root: Path,
    variant_type: str,
    coverage_max: float | None,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    truth_field = truth_count_field(variant_type)
    query_field = query_count_field(variant_type)
    label = variant_label(variant_type)
    accuracy_records = [
        record
        for record in load_accuracy_tsv(accuracy_path)
        if record.caller in MODES
        and record.variant_type == variant_type
        and record.filter_mode == "PASS"
        and (coverage_max is None or float(record.coverage) <= coverage_max)
    ]
    truth_cache = {}
    query_cache = {}
    fn_records = []
    trace_records = []

    for idx, record in enumerate(accuracy_records, start=1):
        sample = record.sample_id
        mode = record.caller
        coverage = float(record.coverage)
        run_id = record.run_id
        root = run_root(project_root, sample, mode, coverage, run_id)
        t_bcf = truth_bcf(project_root, sample, run_id)
        q_bcf = query_bcf(project_root, sample, mode, coverage, run_id)
        if t_bcf not in truth_cache:
            truth_cache[t_bcf] = [
                variant
                for variant in load_normalized_bcf(t_bcf)
                if variant.variant_type == variant_type
            ]
        if q_bcf not in query_cache:
            query_cache[q_bcf] = [
                variant
                for variant in load_normalized_bcf(q_bcf)
                if variant.variant_type == variant_type
            ]
        psp_path = root / "intermediate" / f"{sample}.psp"
        raw_path = root / "raw.vcf.gz"
        truth_variants = truth_cache[t_bcf]
        query_variants = query_cache[q_bcf]
        query_keys = {variant.key for variant in query_variants}
        fn_variants = [variant for variant in truth_variants if variant.key not in query_keys]
        if not fn_variants:
            continue
        psp_records = parse_psp_dump(
            psp_path,
            project_root=project_root,
            psp_to_pileup_bin=psp_to_pileup_bin,
            psp_command_mode=psp_command_mode,
            workspace_root=workspace_root,
            needed_positions={(variant.chrom, variant.pos) for variant in fn_variants},
        )
        raw_records = parse_raw_records(raw_path)
        for variant in fn_variants:
            fn_base = {
                "run_id": run_id,
                "sample_id": sample,
                "mode": mode,
                "coverage": str(coverage),
                "replicate": str(record.replicate),
                "region_stratum": record.region_stratum,
                "filter_mode": record.filter_mode,
                "chrom": variant.chrom,
                "pos": str(variant.pos),
                "ref": variant.ref,
                "alt": variant.alt,
                "truth_qual": str(variant.qual),
                truth_field: str(len(truth_variants)),
                query_field: str(len(query_variants)),
                "reason": "absent_from_caller",
            }
            fn_records.append(fn_base)
            psp = psp_records.get((variant.chrom, variant.pos))
            has_position = psp is not None
            psp_depth = ""
            psp_alleles = ""
            has_alt = False
            psp_alt_count = ""
            psp_alt_forward = ""
            if psp:
                psp_depth = psp["depth"]
                psp_alleles = psp["allele_details"]
                for allele in parse_alleles(psp_alleles):
                    if allele["seq"] == variant.alt:
                        has_alt = True
                        psp_alt_count = allele["num_obs"]
                        psp_alt_forward = allele["fwd"]
                        break
            if not has_position:
                stage = "absent_from_psp_position"
            elif has_alt:
                stage = "psp_has_alt_lost_after_psp"
            else:
                stage = "psp_position_without_exact_alt"
            raw = raw_info(raw_records, variant.chrom, variant.pos, variant.alt)
            if stage == "psp_has_alt_lost_after_psp":
                trace_stage = (
                    "psp_alt_present_raw_exact_but_missing_after_normalization"
                    if raw["raw_exact_alt_gt_has_alt"] == "True"
                    else "psp_alt_present_not_emitted_in_raw_vcf"
                )
            else:
                trace_stage = stage
            trace_records.append(
                {
                    **{
                        key: fn_base[key]
                        for key in (
                            "run_id",
                            "sample_id",
                            "mode",
                            "coverage",
                            "replicate",
                            "region_stratum",
                            "filter_mode",
                            "chrom",
                            "pos",
                            "ref",
                        "alt",
                        truth_field,
                        query_field,
                    )
                },
                    "stage": stage,
                    "psp_has_position": str(has_position),
                    "psp_depth": psp_depth,
                    "psp_has_alt_exact": str(has_alt),
                    "psp_alt_count": psp_alt_count,
                    "psp_alt_forward": psp_alt_forward,
                    "psp_alleles": psp_alleles,
                    **raw,
                    "trace_stage": trace_stage,
                }
            )
        if idx % 20 == 0:
            print(f"processed_runs={idx}/{len(accuracy_records)}", flush=True)

    mode_order = {mode: idx for idx, mode in enumerate(MODES)}

    def sort_key(row: dict[str, object]) -> tuple[float, int, object, int, object, int, object, object]:
        return (
            float(row["coverage"]),
            int(row["replicate"]),
            row["sample_id"],
            mode_order[row["mode"]],
            row["chrom"],
            int(row["pos"]),
            row["ref"],
            row["alt"],
        )

    fn_records.sort(key=sort_key)
    trace_records.sort(key=sort_key)

    groups = defaultdict(list)
    for row in trace_records:
        groups[
            (
                row["run_id"],
                row["sample_id"],
                row["mode"],
                row["coverage"],
                row["replicate"],
                row["region_stratum"],
                row["filter_mode"],
            )
        ].append(row)

    fn_sets = defaultdict(set)
    for row in trace_records:
        key = (row["sample_id"], row["coverage"], row["replicate"], row["mode"])
        fn_sets[key].add((row["chrom"], int(row["pos"]), row["ref"], row["alt"]))

    summary_rows = []
    trace_summary_rows = []
    for (
        run_id,
        sample,
        mode,
        coverage,
        replicate,
        region_stratum,
        filter_mode,
    ), rows in sorted(
        groups.items(),
        key=lambda item: (
            float(item[0][3]),
            int(item[0][4]),
            item[0][1],
            mode_order[item[0][2]],
        ),
    ):
        paired = "join_per_sample_no_dust_no_baq" if mode == "join_per_sample" else "join_per_sample"
        overlap = fn_sets[(sample, coverage, replicate, mode)] & fn_sets[
            (sample, coverage, replicate, paired)
        ]
        standard_only = fn_sets[(sample, coverage, replicate, "join_per_sample")] - fn_sets[
            (sample, coverage, replicate, "join_per_sample_no_dust_no_baq")
        ]
        no_dust_only = fn_sets[(sample, coverage, replicate, "join_per_sample_no_dust_no_baq")] - fn_sets[
            (sample, coverage, replicate, "join_per_sample")
        ]
        stage_counts = Counter(row["stage"] for row in rows)
        trace_counts = Counter(row["trace_stage"] for row in rows)
        depths = [int(row["psp_depth"]) for row in rows if row["psp_depth"]]
        alt_counts = [int(row["psp_alt_count"]) for row in rows if row["psp_alt_count"]]
        summary_rows.append(
            {
                "run_id": run_id,
                "sample_id": sample,
                "mode": mode,
                "coverage": coverage,
                "replicate": replicate,
                "region_stratum": region_stratum,
                "filter_mode": filter_mode,
                f"truth_{label}s": rows[0][truth_field],
                f"query_{label}s": rows[0][query_field],
                f"fn_{label}s": str(len(rows)),
                "absent_from_psp_position": str(stage_counts["absent_from_psp_position"]),
                "psp_position_without_exact_alt": str(stage_counts["psp_position_without_exact_alt"]),
                "psp_has_alt_lost_after_psp": str(stage_counts["psp_has_alt_lost_after_psp"]),
                "median_psp_depth_at_fn": str(median(depths)) if depths else "",
                "median_psp_alt_count_at_fn": str(median(alt_counts)) if alt_counts else "",
                "fn_overlap_between_modes": str(len(overlap)),
                "fn_standard_only": str(len(standard_only)),
                "fn_no_dust_no_baq_only": str(len(no_dust_only)),
            }
        )
        trace_summary_rows.append(
            {
                "run_id": run_id,
                "sample_id": sample,
                "mode": mode,
                "coverage": coverage,
                "replicate": replicate,
                "region_stratum": region_stratum,
                "filter_mode": filter_mode,
                f"fn_{label}s": str(len(rows)),
                "absent_from_psp_position": str(trace_counts["absent_from_psp_position"]),
                "psp_alt_present_not_emitted_in_raw_vcf": str(
                    trace_counts["psp_alt_present_not_emitted_in_raw_vcf"]
                ),
                "psp_alt_present_raw_exact_but_missing_after_normalization": str(
                    trace_counts["psp_alt_present_raw_exact_but_missing_after_normalization"]
                ),
                "psp_position_without_exact_alt": str(
                    trace_counts["psp_position_without_exact_alt"]
                ),
            }
        )

    return fn_records, trace_records, summary_rows, trace_summary_rows


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build join_per_sample INDEL false-negative PSP/trace tables."
    )
    parser.add_argument(
        "--accuracy",
        type=Path,
        default=Path("results/trio_benchmark/tables/accuracy.tsv"),
    )
    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=Path("results/trio_benchmark/tables/join_per_sample_indel_fn"),
    )
    parser.add_argument(
        "--variant-type",
        choices=("SNP", "INDEL"),
        default="INDEL",
    )
    parser.add_argument(
        "--coverage-max",
        type=float,
        help="Only include runs with coverage <= this value.",
    )
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument(
        "--psp-to-pileup-bin",
        default="/opt/join_per_sample_vcfs/target/release/pop_var_caller",
    )
    parser.add_argument(
        "--psp-command-mode",
        choices=("podman", "direct"),
        default="podman",
        help=(
            "Use 'podman' from the host, or 'direct' when the script itself is "
            "already running inside the container."
        ),
    )
    parser.add_argument(
        "--workspace-root",
        type=Path,
        default=Path("/workspace"),
        help="Path to the project root as seen by the PSP reader command.",
    )
    args = parser.parse_args()

    project_root = args.project_root.resolve()
    fn_records, trace_records, summary_rows, trace_summary_rows = build_tables(
        project_root=project_root,
        accuracy_path=args.accuracy,
        output_prefix=args.output_prefix,
        psp_to_pileup_bin=args.psp_to_pileup_bin,
        psp_command_mode=args.psp_command_mode,
        workspace_root=args.workspace_root,
        variant_type=args.variant_type,
        coverage_max=args.coverage_max,
    )
    fn_fields, psp_fields, trace_fields, summary_fields, trace_summary_fields = build_fieldnames(
        args.variant_type
    )
    write_tsv(args.output_prefix.with_suffix(".tsv"), fn_fields, fn_records)
    write_tsv(
        args.output_prefix.with_name(f"{args.output_prefix.name}_psp.tsv"),
        psp_fields,
        trace_records,
    )
    write_tsv(
        args.output_prefix.with_name(f"{args.output_prefix.name}_trace.tsv"),
        trace_fields,
        trace_records,
    )
    write_tsv(
        args.output_prefix.with_name(f"{args.output_prefix.name}_psp_summary.tsv"),
        summary_fields,
        summary_rows,
    )
    write_tsv(
        args.output_prefix.with_name(f"{args.output_prefix.name}_trace_summary.tsv"),
        trace_summary_fields,
        trace_summary_rows,
    )
    print(f"wrote_fn_{variant_label(args.variant_type)}s={len(fn_records)}")
    print(f"wrote_trace_rows={len(trace_records)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
