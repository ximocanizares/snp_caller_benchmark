import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml

from snp_pipeline.caller_interface import (
    build_caller_command,
    ensure_output_bundle,
    validate_manifest,
    write_exit_status,
)
from snp_pipeline.errors import (
    InputValidationError,
    NormalizationError,
    OutputValidationError,
)
from snp_pipeline.toolkit_scripts import caller_wrapper
from snp_pipeline.run_caller import (
    _wait_for_process,
    acquire_caller_execution_lock,
    build_configuration_provenance,
    build_contig_compatibility_report,
    build_execution_fingerprint,
    collect_caller_provenance,
    collect_input_provenance,
    collect_output_metadata,
    index_raw_vcf_if_present,
    main,
    normalize_raw_vcf,
    prepare_output_directory,
    read_caller_version,
    validate_alignment_header,
    validate_input_files,
    validate_output_bundle,
    write_effective_config,
)


class CallerInterfaceTests(unittest.TestCase):
    def setUp(self) -> None:
        # run_caller.main() takes results/.caller_execution.lock in the working
        # directory, the study root it assumes it runs from. Each test gets an
        # empty one of its own, so none writes into this checkout.
        study = tempfile.TemporaryDirectory()
        self.addCleanup(study.cleanup)
        previous = Path.cwd()
        os.chdir(study.name)
        self.addCleanup(os.chdir, previous)

    def _base_manifest(self, caller: str = "freebayes") -> dict:
        return {
            "run": {
                "run_id": "20260603_giab_na12878",
                "sample_id": "NA12878",
                "caller": caller,
            },
            "inputs": {
                "reference_build": "GRCh38",
                "reference_fasta": "source/reference/ref.fa",
                "reference_fasta_fai": "source/reference/ref.fa.fai",
                "reads_bam": "source/bam/sample.bam",
                "reads_bam_bai": "source/bam/sample.bam.bai",
                "intervals_bed": None,
            },
            "resources": {
                "threads": 8,
                "memory_gb": 16,
            },
            "runtime": {
                "telemetry_sampling_interval_seconds": 60,
                "calculate_output_checksums": False,
                "existing_output_policy": "reuse",
            },
            "params": {
                "model_type": None,
                "emit_gvcf": False,
                "min_base_quality": None,
                "min_mapping_quality": None,
            },
            "caller_args": ["--min-alternate-count=2"],
        }

    def _write_input_fixtures(self, project_root: Path, manifest: dict) -> None:
        contents = {
            "reference_fasta": ">chr1\nA\n",
            "reference_fasta_fai": "chr1\t1\t6\t1\t2\n",
            "reads_bam": "alignment fixture\n",
            "reads_bam_bai": "alignment index fixture\n",
            "intervals_bed": "chr1\t0\t1\n",
            "truth_vcf": "truth VCF fixture\n",
            "truth_vcf_tbi": "truth VCF index fixture\n",
            "confident_bed": "chr1\t0\t1\n",
        }
        for field, relative_path in manifest["inputs"].items():
            if field == "reference_build" or relative_path is None:
                continue
            path = project_root / relative_path
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(contents[field], encoding="utf-8")

    def test_validate_manifest_accepts_minimum_valid_shape(self) -> None:
        manifest = self._base_manifest()

        validate_manifest(manifest)

    def test_validate_manifest_rejects_missing_bam_index(self) -> None:
        manifest = self._base_manifest()
        manifest["inputs"]["reads_bam_bai"] = ""

        with self.assertRaises(ValueError):
            validate_manifest(manifest)

    def test_validate_manifest_requires_truth_vcf_and_index_together(self) -> None:
        manifest = self._base_manifest()
        manifest["inputs"]["truth_vcf"] = "source/truth/HG002.vcf.gz"

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(
            raised.exception.code,
            "TRUTH_VCF_INDEX_PAIR_INCOMPLETE",
        )

    def test_validate_manifest_requires_adjacent_truth_vcf_index(self) -> None:
        manifest = self._base_manifest()
        manifest["inputs"]["truth_vcf"] = "source/truth/HG002.vcf.gz"
        manifest["inputs"]["truth_vcf_tbi"] = "source/indexes/HG002.vcf.gz.tbi"

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(
            raised.exception.code,
            "TRUTH_VCF_INDEX_PATH_INVALID",
        )

    def test_validate_manifest_rejects_unsafe_paths_and_invalid_threads(self) -> None:
        manifest = self._base_manifest()
        manifest["inputs"]["reads_bam"] = "../outside/sample.bam"

        with self.assertRaisesRegex(ValueError, "repository-relative"):
            validate_manifest(manifest)

        manifest = self._base_manifest()
        manifest["resources"]["threads"] = 0

        with self.assertRaisesRegex(ValueError, "resources.threads"):
            validate_manifest(manifest)

    def test_validate_manifest_rejects_non_string_caller_arguments(self) -> None:
        manifest = self._base_manifest()
        manifest["caller_args"] = ["--threads", 8]

        with self.assertRaisesRegex(ValueError, "list of strings"):
            validate_manifest(manifest)

    def test_validate_manifest_rejects_invalid_runtime_configuration(self) -> None:
        manifest = self._base_manifest()
        manifest["runtime"]["telemetry_sampling_interval_seconds"] = 0

        with self.assertRaisesRegex(
            ValueError,
            "runtime.telemetry_sampling_interval_seconds",
        ):
            validate_manifest(manifest)

    def test_validate_manifest_rejects_invalid_existing_output_policy(self) -> None:
        manifest = self._base_manifest()
        manifest["runtime"]["existing_output_policy"] = "overwrite"

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(
            raised.exception.code,
            "EXISTING_OUTPUT_POLICY_INVALID",
        )

    def test_execution_fingerprint_changes_with_configuration(self) -> None:
        manifest = self._base_manifest()
        provenance = {
            "reads_bam": {
                "path": "source/bam/sample.bam",
                "size_bytes": 100,
                "mtime_ns": 1,
            }
        }
        caller_provenance = {
            "caller_version": "1.0",
            "container_image": "image:tag",
            "container_image_id": "sha256:id",
            "container_image_digest": "sha256:digest",
        }
        fingerprint, _payload = build_execution_fingerprint(
            manifest=manifest,
            input_provenance=provenance,
            caller_provenance=caller_provenance,
            command=["caller"],
        )

        changed_manifest = self._base_manifest()
        changed_manifest["resources"]["threads"] = 16
        changed_fingerprint, _payload = build_execution_fingerprint(
            manifest=changed_manifest,
            input_provenance=provenance,
            caller_provenance=caller_provenance,
            command=["caller"],
        )

        self.assertNotEqual(fingerprint, changed_fingerprint)

    def test_execution_fingerprint_ignores_output_policy(self) -> None:
        manifest = self._base_manifest()
        fingerprint, _payload = build_execution_fingerprint(
            manifest=manifest,
            input_provenance={},
            caller_provenance={
                "caller_version": "1.0",
                "container_image": "image:tag",
                "container_image_id": "sha256:id",
                "container_image_digest": "sha256:digest",
            },
            command=["caller"],
        )
        manifest["runtime"]["existing_output_policy"] = "replace"
        replacement_fingerprint, _payload = build_execution_fingerprint(
            manifest=manifest,
            input_provenance={},
            caller_provenance={
                "caller_version": "1.0",
                "container_image": "image:tag",
                "container_image_id": "sha256:id",
                "container_image_digest": "sha256:digest",
            },
            command=["caller"],
        )

        self.assertEqual(fingerprint, replacement_fingerprint)

    def test_prepare_output_directory_reuses_complete_matching_run(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir) / "results"
            ensure_output_bundle(output_dir)
            (output_dir / "raw.vcf.gz").write_text("vcf\n", encoding="utf-8")
            (output_dir / "raw.vcf.gz.tbi").write_text("index\n", encoding="utf-8")
            (output_dir / "normalized.vcf.gz").write_text(
                "normalized\n",
                encoding="utf-8",
            )
            (output_dir / "normalized.vcf.gz.tbi").write_text(
                "index\n",
                encoding="utf-8",
            )
            (output_dir / "run_metadata.json").write_text(
                json.dumps({"execution_fingerprint": "same"}),
                encoding="utf-8",
            )
            (output_dir / "exit_status.json").write_text(
                json.dumps({"success": True, "exit_code": 0}),
                encoding="utf-8",
            )
            sentinel = output_dir / "stdout.log"
            sentinel.write_text("original\n", encoding="utf-8")

            with patch("snp_pipeline.run_caller.subprocess.run"):
                reused = prepare_output_directory(
                    output_dir,
                    policy="reuse",
                    fingerprint="same",
                )

            self.assertTrue(reused)
            self.assertEqual(sentinel.read_text(encoding="utf-8"), "original\n")

    def test_prepare_output_directory_rejects_mismatched_run_without_changes(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir) / "results"
            ensure_output_bundle(output_dir)
            status_path = output_dir / "exit_status.json"
            status_path.write_text(
                json.dumps({"success": True, "exit_code": 0}),
                encoding="utf-8",
            )
            (output_dir / "run_metadata.json").write_text(
                json.dumps({"execution_fingerprint": "old"}),
                encoding="utf-8",
            )
            original_status = status_path.read_bytes()

            with self.assertRaises(OutputValidationError) as raised:
                prepare_output_directory(
                    output_dir,
                    policy="reuse",
                    fingerprint="new",
                )

            self.assertEqual(raised.exception.code, "EXISTING_RUN_NOT_REUSABLE")
            self.assertEqual(status_path.read_bytes(), original_status)

    def test_prepare_output_directory_fail_policy_rejects_any_content(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir) / "results"
            output_dir.mkdir()
            (output_dir / "sentinel").write_text("keep\n", encoding="utf-8")

            with self.assertRaises(OutputValidationError) as raised:
                prepare_output_directory(
                    output_dir,
                    policy="fail",
                    fingerprint="new",
                )

            self.assertEqual(raised.exception.code, "OUTPUT_DIRECTORY_EXISTS")
            self.assertTrue((output_dir / "sentinel").exists())

    def test_prepare_output_directory_replace_policy_is_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir) / "results"
            output_dir.mkdir()
            (output_dir / "sentinel").write_text("remove\n", encoding="utf-8")

            reused = prepare_output_directory(
                output_dir,
                policy="replace",
                fingerprint="new",
            )

            self.assertFalse(reused)
            self.assertFalse((output_dir / "sentinel").exists())
            self.assertTrue((output_dir / "exit_status.json").exists())

    def test_collect_output_metadata_records_sizes_without_checksums(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_bytes(b"vcf")
            (output_dir / "raw.vcf.gz.tbi").write_bytes(b"index")
            (output_dir / "normalized.vcf.gz").write_bytes(b"normalized")
            (output_dir / "normalized.vcf.gz.tbi").write_bytes(b"index")
            intermediate_dir = output_dir / "intermediate"
            intermediate_dir.mkdir()
            (intermediate_dir / "NA12878.psp").write_bytes(b"psp-data")

            outputs = collect_output_metadata(
                output_dir,
                calculate_checksums=False,
            )

            self.assertEqual(outputs["raw.vcf.gz"]["size_bytes"], 3)
            self.assertEqual(outputs["normalized.vcf.gz"]["size_bytes"], 10)
            self.assertEqual(
                outputs["intermediate/NA12878.psp"],
                {
                    "path": "intermediate/NA12878.psp",
                    "size_bytes": 8,
                },
            )
            self.assertNotIn("checksum", outputs["raw.vcf.gz"])
            self.assertNotIn("raw.g.vcf.gz", outputs)

    def test_collect_output_metadata_calculates_md5_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_bytes(b"vcf")
            intermediate_dir = output_dir / "intermediate"
            intermediate_dir.mkdir()
            (intermediate_dir / "NA12878.psp").write_bytes(b"psp")

            outputs = collect_output_metadata(
                output_dir,
                calculate_checksums=True,
            )

            self.assertEqual(
                outputs["raw.vcf.gz"]["checksum"],
                {
                    "algorithm": "md5",
                    "value": "184744767c2457c4889b493b2f9f4bee",
                    "source": "calculated",
                },
            )
            self.assertNotIn("checksum", outputs["intermediate/NA12878.psp"])

    def test_build_configuration_provenance_records_cli_origins(self) -> None:
        provenance = build_configuration_provenance(
            manifest_path="config/manifests/run.yaml",
            caller="freebayes",
            caller_args=["--min-alternate-count=3"],
        )

        self.assertEqual(provenance["manifest"], "config/manifests/run.yaml")
        self.assertEqual(
            provenance["cli_overrides"],
            {
                "run.caller": {
                    "option": "--caller",
                    "value": "freebayes",
                },
                "caller_args": {
                    "option": "--caller-arg",
                    "appended_values": ["--min-alternate-count=3"],
                },
            },
        )

    def test_caller_execution_lock_records_owner(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)

            lock_file, lock_path, wait_seconds = acquire_caller_execution_lock(
                project_root
            )
            try:
                payload = json.loads(lock_path.read_text(encoding="utf-8"))
                self.assertEqual(payload["pid"], os.getpid())
                self.assertGreaterEqual(wait_seconds, 0)
                self.assertEqual(
                    lock_path,
                    project_root / "results" / ".caller_execution.lock",
                )
            finally:
                lock_file.close()

    def test_wait_for_process_does_not_delay_completed_run(self) -> None:
        process = unittest.mock.Mock()
        process.poll.return_value = None

        self.assertTrue(_wait_for_process(process, timeout_seconds=180))
        process.wait.assert_called_once_with(timeout=180)

    def test_wait_for_process_reports_sampling_timeout(self) -> None:
        process = unittest.mock.Mock()
        process.poll.return_value = None
        process.wait.side_effect = subprocess.TimeoutExpired(
            cmd=["caller"],
            timeout=180,
        )

        self.assertFalse(_wait_for_process(process, timeout_seconds=180))

    def test_validate_manifest_accepts_declared_input_md5(self) -> None:
        manifest = self._base_manifest()
        manifest["input_checksums"] = {
            "reads_bam": {
                "algorithm": "md5",
                "value": "a" * 32,
            }
        }

        validate_manifest(manifest)

    def test_validate_manifest_rejects_invalid_declared_checksum(self) -> None:
        manifest = self._base_manifest()
        manifest["input_checksums"] = {
            "reads_bam": {
                "algorithm": "sha256",
                "value": "a" * 64,
            }
        }

        with self.assertRaisesRegex(ValueError, "algorithm must be 'md5'"):
            validate_manifest(manifest)

    def test_build_command_for_freebayes(self) -> None:
        manifest = self._base_manifest("freebayes")
        output_dir = Path("results/run/freebayes/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertEqual(command[0], str(caller_wrapper("freebayes").path))
        self.assertIn("run-pipeline", command)
        self.assertIn("--reference", command)
        self.assertIn("/workspace/source/reference/ref.fa", command)
        self.assertIn("--alignment", command)
        self.assertIn("/workspace/source/bam/sample.bam", command)
        self.assertIn("--output-vcf", command)
        self.assertIn(
            "/workspace/results/run/freebayes/NA12878/raw.vcf.gz",
            command,
        )
        self.assertIn("--min-alternate-count=2", command)

    def test_build_command_rejects_absolute_output_directory(self) -> None:
        with self.assertRaisesRegex(ValueError, "output_dir"):
            build_caller_command(self._base_manifest(), Path("/tmp/results"))

    def test_build_command_rejects_project_root_output_directory(self) -> None:
        with self.assertRaises(InputValidationError) as raised:
            build_caller_command(self._base_manifest(), Path("."))

        self.assertEqual(raised.exception.code, "OUTPUT_DIRECTORY_UNSAFE")

    def test_build_command_for_freebayes_passes_intervals_bed(self) -> None:
        manifest = self._base_manifest("freebayes")
        manifest["inputs"]["intervals_bed"] = "source/regions.bed"
        output_dir = Path("results/run/freebayes/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertIn("--targets", command)
        self.assertIn("/workspace/source/regions.bed", command)

    def test_build_command_for_gatk(self) -> None:
        manifest = self._base_manifest("gatk")
        output_dir = Path("results/run/gatk/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertEqual(command[0], str(caller_wrapper("gatk").path))
        self.assertIn("HaplotypeCaller", command)
        self.assertIn("-R", command)
        self.assertIn("/workspace/source/reference/ref.fa", command)
        self.assertIn("-I", command)
        self.assertIn("/workspace/source/bam/sample.bam", command)
        self.assertIn("-O", command)
        self.assertIn(
            "/workspace/results/run/gatk/NA12878/raw.vcf.gz",
            command,
        )
        thread_option_index = command.index("--native-pair-hmm-threads")
        self.assertEqual(command[thread_option_index + 1], "8")

    def test_build_command_for_gatk_preserves_explicit_threads(self) -> None:
        manifest = self._base_manifest("gatk")
        manifest["caller_args"] = ["--native-pair-hmm-threads=4"]

        command = build_caller_command(
            manifest,
            Path("results/run/gatk/NA12878"),
        )

        self.assertEqual(command.count("--native-pair-hmm-threads"), 0)
        self.assertEqual(command[-1], "--native-pair-hmm-threads=4")

    def test_build_command_for_gatk_passes_intervals_bed(self) -> None:
        manifest = self._base_manifest("gatk")
        manifest["inputs"]["intervals_bed"] = "source/regions.bed"
        output_dir = Path("results/run/gatk/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertIn("-L", command)
        self.assertIn("/workspace/source/regions.bed", command)

    def test_build_command_for_deepvariant_requires_model_type(self) -> None:
        manifest = self._base_manifest("deepvariant")
        output_dir = Path("results/run/deepvariant/NA12878")

        with self.assertRaises(ValueError):
            build_caller_command(manifest, output_dir)

        manifest["params"]["model_type"] = "WGS"
        command = build_caller_command(manifest, output_dir)

        self.assertEqual(command[0], str(caller_wrapper("deepvariant").path))
        self.assertEqual(command[1], ".")
        self.assertIn("results/run/deepvariant/NA12878", command)
        self.assertIn("WGS", command)
        self.assertIn("source/reference/ref.fa", command)
        self.assertIn("source/bam/sample.bam", command)
        self.assertIn("--num_shards=8", command)

    def test_build_command_for_deepvariant_preserves_explicit_threads(self) -> None:
        manifest = self._base_manifest("deepvariant")
        manifest["params"]["model_type"] = "WGS"
        manifest["caller_args"] = ["--num_shards", "4"]

        command = build_caller_command(
            manifest,
            Path("results/run/deepvariant/NA12878"),
        )

        self.assertEqual(command.count("--num_shards"), 1)
        self.assertNotIn("--num_shards=8", command)
        self.assertEqual(command[-2:], ["--num_shards", "4"])

    def test_build_command_for_deepvariant_passes_intervals_bed(self) -> None:
        manifest = self._base_manifest("deepvariant")
        manifest["params"]["model_type"] = "WGS"
        manifest["inputs"]["intervals_bed"] = "config/intervals/sl4ch00.bed"
        output_dir = Path("results/run/deepvariant/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertIn("--regions", command)
        self.assertIn("/input/config/intervals/sl4ch00.bed", command)

    def test_build_command_for_join_per_sample_runs_psp_pipeline(self) -> None:
        manifest = self._base_manifest("join_per_sample")
        manifest["caller_args"] = []
        manifest["inputs"]["repeat_catalog"] = "data/repeat_catalogs/ref.repeats.parquet"
        output_dir = Path("results/run/join_per_sample/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertEqual(command[0], str(caller_wrapper("join_per_sample").path))
        self.assertIn("run-pipeline", command)
        self.assertIn("--reference", command)
        self.assertIn("/workspace/source/reference/ref.fa", command)
        self.assertIn("--alignment", command)
        self.assertIn("/workspace/source/bam/sample.bam", command)
        # The psp directory replaces the old single psp file: generate-psps names
        # each file after the sample it walked.
        self.assertIn("--psp-dir", command)
        self.assertIn(
            "/workspace/results/run/join_per_sample/NA12878/intermediate",
            command,
        )
        self.assertIn("--output-vcf", command)
        self.assertIn(
            "/workspace/results/run/join_per_sample/NA12878/raw.vcf.gz",
            command,
        )
        # The repeat catalog is mandatory for this caller and must be explicit:
        # a catalog built under different repeat criteria changes every call.
        self.assertIn("--catalog", command)
        self.assertIn(
            "/workspace/data/repeat_catalogs/ref.repeats.parquet",
            command,
        )
        self.assertIn("--threads", command)
        self.assertIn("8", command)
        self.assertNotIn("--psp", command)
        # No cohort to fit: the run says so explicitly rather than implying a
        # fit it never made.
        self.assertIn("--defaults", command)
        self.assertNotIn("--parameters", command)

    def test_build_command_for_join_per_sample_uses_cohort_parameters(self) -> None:
        manifest = self._base_manifest("join_per_sample")
        manifest["caller_args"] = []
        manifest["inputs"]["repeat_catalog"] = "data/repeat_catalogs/ref.repeats.parquet"
        manifest["inputs"]["parameters_file"] = (
            "results/trio_common_100/join_per_sample/cohort/parameters.json"
        )

        command = build_caller_command(
            manifest,
            Path("results/trio_common_100/join_per_sample/NA12878"),
        )

        self.assertIn("--parameters", command)
        self.assertIn(
            "/workspace/results/trio_common_100/join_per_sample/cohort/parameters.json",
            command,
        )
        self.assertNotIn("--defaults", command)

    def test_build_command_for_join_per_sample_requires_repeat_catalog(self) -> None:
        manifest = self._base_manifest("join_per_sample")
        manifest["caller_args"] = []
        manifest["inputs"].pop("repeat_catalog", None)

        with self.assertRaises(InputValidationError) as raised:
            build_caller_command(
                manifest,
                Path("results/run/join_per_sample/NA12878"),
            )

        self.assertEqual(raised.exception.code, "CALLER_INPUT_MISSING")

    def test_ensure_output_bundle_creates_required_artifacts(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            ensure_output_bundle(output_dir)

            required = [
                "run_metadata.json",
                "effective_config.yaml",
                "command.sh",
                "stdout.log",
                "stderr.log",
                "resource_usage.jsonl",
                "exit_status.json",
            ]
            for name in required:
                self.assertTrue((output_dir / name).exists(), name)

    def test_write_exit_status_contract(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            ensure_output_bundle(output_dir)

            write_exit_status(
                output_dir=output_dir,
                success=False,
                exit_code=2,
                stage="input_validation",
                message="Missing BAM index",
            )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(payload["success"], False)
            self.assertEqual(payload["exit_code"], 2)
            self.assertEqual(payload["stage"], "input_validation")
            self.assertEqual(payload["message"], "Missing BAM index")

    def test_write_exit_status_includes_typed_error_details(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            ensure_output_bundle(output_dir)
            error = InputValidationError(
                "BAM index is missing.",
                code="INPUT_FILE_MISSING",
                context={
                    "field": "inputs.reads_bam_bai",
                    "path": "source/sample.cram.crai",
                },
            )

            write_exit_status(
                output_dir=output_dir,
                success=False,
                exit_code=error.exit_code,
                stage=error.stage,
                message=str(error),
                error=error,
            )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(payload["error_type"], "InputValidationError")
            self.assertEqual(payload["error_code"], "INPUT_FILE_MISSING")
            self.assertEqual(payload["context"]["field"], "inputs.reads_bam_bai")

    def test_write_effective_config_uses_yaml_format(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            manifest = self._base_manifest("freebayes")

            write_effective_config(output_dir, manifest)

            raw_text = (output_dir / "effective_config.yaml").read_text(encoding="utf-8")
            self.assertTrue(raw_text.startswith("caller_args:"))
            self.assertEqual(yaml.safe_load(raw_text), manifest)

    def test_index_raw_vcf_if_present_sorts_before_tabix(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            raw_vcf = output_dir / "raw.vcf.gz"
            raw_vcf.write_text("placeholder\n", encoding="utf-8")
            sorted_vcf = output_dir / "raw.sorted.vcf.gz"

            def run_command(command: list[str], **_kwargs: object) -> None:
                if command[:2] == ["bcftools", "sort"]:
                    sorted_vcf.write_text("sorted\n", encoding="utf-8")

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=run_command,
            ) as subprocess_run:
                index_raw_vcf_if_present(output_dir, caller_exit_code=0)

            subprocess_run.assert_any_call(
                [
                    "bcftools",
                    "sort",
                    "--output-type",
                    "z",
                    "--output",
                    str(sorted_vcf),
                    str(raw_vcf),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            subprocess_run.assert_any_call(
                ["tabix", "-f", "-p", "vcf", str(raw_vcf)],
                check=True,
            )
            self.assertEqual(raw_vcf.read_text(encoding="utf-8"), "sorted\n")

    def test_index_raw_vcf_if_present_skips_failed_callers(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_text("placeholder\n", encoding="utf-8")

            with patch("snp_pipeline.run_caller.subprocess.run") as subprocess_run:
                index_raw_vcf_if_present(output_dir, caller_exit_code=1)

            subprocess_run.assert_not_called()

    def test_normalize_raw_vcf_writes_and_indexes_canonical_output(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            raw_vcf = output_dir / "raw.vcf.gz"
            raw_vcf.write_text("placeholder\n", encoding="utf-8")
            reference_fasta = Path("source/reference/ref.fa")

            with patch("snp_pipeline.run_caller.subprocess.run") as subprocess_run:
                metadata = normalize_raw_vcf(
                    output_dir,
                    reference_fasta=reference_fasta,
                    caller_exit_code=0,
                )

            normalized_vcf = output_dir / "normalized.vcf.gz"
            self.assertEqual(subprocess_run.call_count, 2)
            subprocess_run.assert_any_call(
                [
                    "bcftools",
                    "norm",
                    "--fasta-ref",
                    str(reference_fasta),
                    "--multiallelics",
                    "-any",
                    "--output-type",
                    "z",
                    "--output",
                    str(normalized_vcf),
                    str(raw_vcf),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            subprocess_run.assert_any_call(
                ["tabix", "-f", "-p", "vcf", str(normalized_vcf)],
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertEqual(metadata["output"], "normalized.vcf.gz")
            self.assertTrue(metadata["split_multiallelic"])
            self.assertTrue(metadata["left_aligned"])

    def test_normalize_raw_vcf_records_every_pass_it_ran(self) -> None:
        """The record has to cover the whole of what ran, not its first pass.

        Normalizing writes the VCF and then indexes it, and the index pass used
        to appear nowhere in ``run_metadata["normalization"]``: the manifest
        described a normalization that had produced a ``.tbi`` by itself. What
        is expected here is derived from the argv the run handed out rather
        than written down again, so it says the record is complete instead of
        saying the flags are still spelled the way they were.
        """
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_text("placeholder\n", encoding="utf-8")

            with patch("snp_pipeline.run_caller.subprocess.run") as subprocess_run:
                metadata = normalize_raw_vcf(
                    output_dir,
                    reference_fasta=Path("source/reference/ref.fa"),
                    caller_exit_code=0,
                )

            ran = [call.args[0] for call in subprocess_run.call_args_list]
            recorded = [
                metadata[key] for key in ("command", "index_command") if key in metadata
            ]
            self.assertEqual(
                recorded, ran, "the record does not cover every pass that ran"
            )

    def test_normalize_raw_vcf_names_the_pass_that_failed(self) -> None:
        """A failure reports the argv it is about, not the first one in the function.

        Both handlers wrapped both passes, so a ``tabix`` that would not start
        was reported with the ``bcftools norm`` argv, and one that failed was
        reported with ``exc.cmd`` -- whichever of the two the exception
        happened to carry -- under a message about normalization either way.
        """
        for failure, expected_tool in (
            (FileNotFoundError("tabix"), "tabix"),
            (
                subprocess.CalledProcessError(1, ["tabix"], stderr="was not bgzipped"),
                "tabix",
            ),
        ):
            with self.subTest(failure=type(failure).__name__):
                with tempfile.TemporaryDirectory() as temp_dir:
                    output_dir = Path(temp_dir)
                    (output_dir / "raw.vcf.gz").write_text("placeholder\n", encoding="utf-8")

                    def only_the_index_pass_fails(command, **kwargs):
                        if command[0] == expected_tool:
                            raise failure
                        return subprocess.CompletedProcess(command, 0, "", "")

                    with patch(
                        "snp_pipeline.run_caller.subprocess.run",
                        side_effect=only_the_index_pass_fails,
                    ):
                        with self.assertRaises(NormalizationError) as raised:
                            normalize_raw_vcf(
                                output_dir,
                                reference_fasta=Path("source/reference/ref.fa"),
                                caller_exit_code=0,
                            )

                    self.assertEqual(
                        raised.exception.context["command"][0],
                        expected_tool,
                    )

    def test_normalize_raw_vcf_reports_explicit_command_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_text(
                "placeholder\n",
                encoding="utf-8",
            )
            failed = subprocess.CalledProcessError(
                1,
                ["bcftools", "norm"],
                stderr="reference allele mismatch",
            )

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=failed,
            ):
                with self.assertRaises(NormalizationError) as raised:
                    normalize_raw_vcf(
                        output_dir,
                        reference_fasta=Path("source/reference/ref.fa"),
                        caller_exit_code=0,
                    )

            self.assertEqual(
                raised.exception.code,
                "NORMALIZATION_COMMAND_FAILED",
            )
            self.assertIn("reference allele mismatch", str(raised.exception))

    def test_validate_input_files_accepts_readable_non_empty_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            self._write_input_fixtures(project_root, manifest)

            header = subprocess.CompletedProcess(
                args=["samtools", "view", "-H"],
                returncode=0,
                stdout=(
                    "@HD\tVN:1.6\n"
                    "@SQ\tSN:chr1\tLN:1\n"
                    "@RG\tID:rg1\tSM:NA12878\tPL:ILLUMINA\n"
                ),
                stderr="",
            )
            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=[None, header, None],
            ) as subprocess_run:
                read_groups = validate_input_files(
                    manifest,
                    project_root=project_root,
                )

            self.assertEqual(
                read_groups,
                [{"ID": "rg1", "SM": "NA12878", "PL": "ILLUMINA"}],
            )
            self.assertEqual(subprocess_run.call_count, 3)
            subprocess_run.assert_any_call(
                [
                    "samtools",
                    "view",
                    "-H",
                    str(project_root / manifest["inputs"]["reads_bam"]),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            subprocess_run.assert_any_call(
                [
                    "samtools",
                    "quickcheck",
                    "-v",
                    str(project_root / manifest["inputs"]["reads_bam"]),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            subprocess_run.assert_any_call(
                [
                    "samtools",
                    "idxstats",
                    str(project_root / manifest["inputs"]["reads_bam"]),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )

    def test_validate_input_files_rejects_alignment_contig_length_mismatch(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            self._write_input_fixtures(project_root, manifest)
            header = subprocess.CompletedProcess(
                args=["samtools", "view", "-H"],
                returncode=0,
                stdout="@SQ\tSN:chr1\tLN:2\n@RG\tID:rg1\tSM:NA12878\n",
                stderr="",
            )

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=[None, header],
            ):
                with self.assertRaises(InputValidationError) as raised:
                    validate_input_files(manifest, project_root=project_root)

            self.assertEqual(raised.exception.code, "CONTIG_LENGTH_MISMATCH")
            self.assertEqual(raised.exception.context["source"], "alignment")
            self.assertEqual(raised.exception.context["contig"], "chr1")

    def test_validate_input_files_rejects_bed_interval_outside_reference(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            manifest["inputs"]["intervals_bed"] = "source/regions/test.bed"
            self._write_input_fixtures(project_root, manifest)
            (project_root / manifest["inputs"]["intervals_bed"]).write_text(
                "chr1\t0\t2\n",
                encoding="utf-8",
            )

            with self.assertRaises(InputValidationError) as raised:
                validate_input_files(manifest, project_root=project_root)

            self.assertEqual(
                raised.exception.code,
                "BED_INTERVAL_OUT_OF_BOUNDS",
            )
            self.assertEqual(raised.exception.context["contig"], "chr1")

    def test_validate_input_files_checks_truth_vcf_header_and_index(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            manifest["inputs"].update(
                {
                    "truth_vcf": "source/truth/HG002.vcf.gz",
                    "truth_vcf_tbi": "source/truth/HG002.vcf.gz.tbi",
                    "confident_bed": "source/truth/HG002.bed",
                }
            )
            self._write_input_fixtures(project_root, manifest)
            alignment_header = subprocess.CompletedProcess(
                args=["samtools", "view", "-H"],
                returncode=0,
                stdout="@SQ\tSN:chr1\tLN:1\n@RG\tID:rg1\tSM:NA12878\n",
                stderr="",
            )
            truth_header = subprocess.CompletedProcess(
                args=["bcftools", "view", "--header-only"],
                returncode=0,
                stdout=(
                    "##fileformat=VCFv4.2\n"
                    "##contig=<ID=chr1,length=2>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                ),
                stderr="",
            )
            truth_index = subprocess.CompletedProcess(
                args=["tabix", "--list-chroms"],
                returncode=0,
                stdout="chr1\n",
                stderr="",
            )

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=[
                    None,
                    alignment_header,
                    None,
                    truth_header,
                    truth_index,
                ],
            ):
                with self.assertRaises(InputValidationError) as raised:
                    validate_input_files(manifest, project_root=project_root)

            self.assertEqual(raised.exception.code, "CONTIG_LENGTH_MISMATCH")
            self.assertEqual(raised.exception.context["source"], "truth_vcf")

    def test_build_contig_compatibility_report_summarizes_evaluable_contigs(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            manifest["inputs"].update(
                {
                    "intervals_bed": "source/truth/HG002.bed",
                    "truth_vcf": "source/truth/HG002.vcf.gz",
                    "truth_vcf_tbi": "source/truth/HG002.vcf.gz.tbi",
                    "confident_bed": "source/truth/HG002.bed",
                }
            )
            self._write_input_fixtures(project_root, manifest)
            alignment_header = subprocess.CompletedProcess(
                args=["samtools", "view", "-H"],
                returncode=0,
                stdout="@SQ\tSN:chr1\tLN:1\n@RG\tID:rg1\tSM:NA12878\n",
                stderr="",
            )
            truth_header = subprocess.CompletedProcess(
                args=["bcftools", "view", "--header-only"],
                returncode=0,
                stdout="##contig=<ID=chr1,length=1>\n",
                stderr="",
            )
            truth_index = subprocess.CompletedProcess(
                args=["tabix", "--list-chroms"],
                returncode=0,
                stdout="chr1\n",
                stderr="",
            )

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=[alignment_header, truth_header, truth_index],
            ):
                report = build_contig_compatibility_report(
                    manifest,
                    project_root=project_root,
                )

            self.assertEqual(
                [row["source"] for row in report["sources"]],
                [
                    "reference_fai",
                    "alignment_header",
                    "intervals_bed",
                    "confident_bed",
                    "truth_vcf",
                ],
            )
            self.assertEqual(
                report["contigs"],
                [
                    {
                        "contig": "chr1",
                        "reference_length": 1,
                        "alignment_length": 1,
                        "truth_length": 1,
                        "truth_indexed": True,
                        "in_intervals_bed": True,
                        "in_confident_bed": True,
                        "status": "compatible",
                    }
                ],
            )

    def test_validate_alignment_header_rejects_missing_read_groups(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["samtools", "view", "-H"],
            returncode=0,
            stdout="@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n",
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            return_value=completed,
        ):
            with self.assertRaises(InputValidationError) as raised:
                validate_alignment_header(
                    Path("sample.cram"),
                    expected_sample_id="HG002",
                )

        self.assertEqual(raised.exception.code, "READ_GROUP_MISSING")

    def test_validate_alignment_header_rejects_missing_sample_name(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["samtools", "view", "-H"],
            returncode=0,
            stdout="@RG\tID:rg1\tPL:ILLUMINA\n",
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            return_value=completed,
        ):
            with self.assertRaises(InputValidationError) as raised:
                validate_alignment_header(
                    Path("sample.cram"),
                    expected_sample_id="HG002",
                )

        self.assertEqual(raised.exception.code, "READ_GROUP_SAMPLE_MISSING")

    def test_validate_alignment_header_rejects_multiple_samples(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["samtools", "view", "-H"],
            returncode=0,
            stdout="@RG\tID:rg1\tSM:HG002\n@RG\tID:rg2\tSM:HG003\n",
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            return_value=completed,
        ):
            with self.assertRaises(InputValidationError) as raised:
                validate_alignment_header(
                    Path("sample.cram"),
                    expected_sample_id="HG002",
                )

        self.assertEqual(raised.exception.code, "ALIGNMENT_MULTIPLE_SAMPLES")
        self.assertEqual(
            raised.exception.context["observed_sample_ids"],
            ["HG002", "HG003"],
        )

    def test_validate_alignment_header_rejects_sample_mismatch(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["samtools", "view", "-H"],
            returncode=0,
            stdout="@RG\tID:rg1\tSM:HG003\n",
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            return_value=completed,
        ):
            with self.assertRaises(InputValidationError) as raised:
                validate_alignment_header(
                    Path("sample.cram"),
                    expected_sample_id="HG002",
                )

        self.assertEqual(raised.exception.code, "SAMPLE_ID_MISMATCH")
        self.assertEqual(raised.exception.context["expected_sample_id"], "HG002")
        self.assertEqual(raised.exception.context["observed_sample_id"], "HG003")

    def test_collect_input_provenance_reuses_md5_sidecar(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            self._write_input_fixtures(project_root, manifest)
            reads_path = project_root / manifest["inputs"]["reads_bam"]
            Path(f"{reads_path}.md5").write_text(
                f"{'a' * 32}  {reads_path.name}\n",
                encoding="ascii",
            )

            provenance = collect_input_provenance(
                manifest,
                project_root=project_root,
                alignment_read_groups=[
                    {
                        "ID": "rg1",
                        "SM": "NA12878",
                        "PL": "ILLUMINA",
                        "LB": "library1",
                        "PU": "unit1",
                    }
                ],
            )

            self.assertEqual(
                provenance["reads_bam"]["checksum"],
                {
                    "algorithm": "md5",
                    "value": "a" * 32,
                    "source": "sidecar",
                    "verification": "not_rechecked",
                    "sidecar": f"{reads_path}.md5",
                },
            )
            self.assertNotIn(
                "checksum",
                provenance["reference_fasta"],
            )
            self.assertEqual(
                provenance["reads_bam"]["read_groups"],
                [
                    {
                        "ID": "rg1",
                        "SM": "NA12878",
                        "PL": "ILLUMINA",
                        "LB": "library1",
                        "PU": "unit1",
                    }
                ],
            )

    def test_collect_input_provenance_uses_declared_md5(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            manifest["input_checksums"] = {
                "reads_bam": {
                    "algorithm": "md5",
                    "value": "B" * 32,
                }
            }
            self._write_input_fixtures(project_root, manifest)

            provenance = collect_input_provenance(
                manifest,
                project_root=project_root,
            )

            self.assertEqual(
                provenance["reads_bam"]["checksum"],
                {
                    "algorithm": "md5",
                    "value": "b" * 32,
                    "source": "manifest",
                    "verification": "not_rechecked",
                },
            )

    def test_collect_input_provenance_rejects_checksum_conflict(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            manifest["input_checksums"] = {
                "reads_bam": {
                    "algorithm": "md5",
                    "value": "b" * 32,
                }
            }
            self._write_input_fixtures(project_root, manifest)
            reads_path = project_root / manifest["inputs"]["reads_bam"]
            Path(f"{reads_path}.md5").write_text(
                f"{'a' * 32}  {reads_path.name}\n",
                encoding="ascii",
            )

            with self.assertRaises(InputValidationError) as raised:
                collect_input_provenance(
                    manifest,
                    project_root=project_root,
                )
            self.assertEqual(raised.exception.code, "INPUT_CHECKSUM_CONFLICT")
            self.assertEqual(
                raised.exception.context["field"],
                "inputs.reads_bam",
            )

    def test_collect_caller_provenance_reads_wrapper_version(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["freebayes", "--version"],
            returncode=0,
            stdout="version:  v1.3.6\n",
            stderr="",
        )
        with (
            patch.dict(
                os.environ,
                {
                    "SNP_PIPELINE_CONTAINER_IMAGE": "localhost/snp-pipeline:py3.13.12",
                    "SNP_PIPELINE_CONTAINER_IMAGE_ID": "sha256:image-id",
                    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:image-digest",
                },
            ),
            patch(
                "snp_pipeline.run_caller.subprocess.run",
                return_value=completed,
            ),
        ):
            provenance = collect_caller_provenance("freebayes")

        self.assertEqual(provenance["caller_version"], "version:  v1.3.6")
        self.assertEqual(
            provenance["container_image"],
            "localhost/snp-pipeline:py3.13.12",
        )
        self.assertEqual(provenance["container_image_id"], "sha256:image-id")
        self.assertEqual(
            provenance["container_image_digest"],
            "sha256:image-digest",
        )

    def test_collect_caller_provenance_requires_version(self) -> None:
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            side_effect=subprocess.CalledProcessError(
                1,
                ["freebayes", "--version"],
            ),
        ):
            with self.assertRaises(InputValidationError) as raised:
                collect_caller_provenance("freebayes")

        self.assertEqual(raised.exception.code, "CALLER_VERSION_UNAVAILABLE")

    def test_a_wrapper_is_asked_its_version_from_the_workspace_it_names(self) -> None:
        """The wrapper is the toolkit's wherever it runs from, and a stage that
        does not run from the workspace still says which one it means."""
        wrapper = str(caller_wrapper("gatk").path)
        completed = subprocess.CompletedProcess(
            args=[wrapper, "--version"],
            returncode=0,
            stdout="The Genome Analysis Toolkit (GATK) v4.6.2.0\nHTSJDK Version: 4.2.0\n",
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run", return_value=completed
        ) as run:
            version = read_caller_version("gatk", cwd=Path("/path/to/study"))

        self.assertEqual(version, "The Genome Analysis Toolkit (GATK) v4.6.2.0")
        self.assertEqual(run.call_args.args[0], [wrapper, "--version"])
        self.assertEqual(run.call_args.kwargs["cwd"], Path("/path/to/study"))

    def test_collect_deepvariant_provenance_inspects_image(self) -> None:
        completed = subprocess.CompletedProcess(
            args=["podman", "image", "inspect"],
            returncode=0,
            stdout=json.dumps(
                {
                    "Id": "sha256:deepvariant-image-id",
                    "Digest": "sha256:deepvariant-digest",
                }
            ),
            stderr="",
        )
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            return_value=completed,
        ):
            provenance = collect_caller_provenance("deepvariant")

        self.assertEqual(provenance["caller_version"], "1.10.0")
        self.assertEqual(
            provenance["container_image_digest"],
            "sha256:deepvariant-digest",
        )

    def test_collect_deepvariant_provenance_requires_image_identity(self) -> None:
        with patch(
            "snp_pipeline.run_caller.subprocess.run",
            side_effect=FileNotFoundError("podman missing"),
        ):
            with self.assertRaises(InputValidationError) as raised:
                collect_caller_provenance("deepvariant")

        self.assertEqual(
            raised.exception.code,
            "CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE",
        )

    def test_collect_join_per_sample_provenance_reads_the_images_pvc_commit(
        self,
    ) -> None:
        """The commit the image recorded when it compiled pvc, not a version a
        host-side launcher measured on a checkout and handed in."""
        with tempfile.TemporaryDirectory() as temp_dir:
            commit_file = Path(temp_dir) / "pvc-commit"
            commit_file.write_text("a" * 40 + "\n", encoding="ascii")
            with patch.dict(
                os.environ,
                {
                    "SNP_PIPELINE_CALLER_VERSION": "b" * 40,
                    "SNP_PIPELINE_CONTAINER_IMAGE": "image:tag",
                    "SNP_PIPELINE_CONTAINER_IMAGE_ID": "sha256:id",
                    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:digest",
                },
            ), patch("snp_pipeline.run_caller.PVC_COMMIT_PATH", commit_file):
                provenance = collect_caller_provenance("join_per_sample")

        self.assertEqual(provenance["caller_version"], "a" * 40)
        self.assertEqual(provenance["container_image_id"], "sha256:id")

    def test_collect_join_per_sample_provenance_refuses_an_image_without_pvc(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            with patch.dict(
                os.environ,
                {
                    "SNP_PIPELINE_CONTAINER_IMAGE": "image:tag",
                    "SNP_PIPELINE_CONTAINER_IMAGE_ID": "sha256:id",
                    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:digest",
                },
            ), patch(
                "snp_pipeline.run_caller.PVC_COMMIT_PATH", Path(temp_dir) / "absent"
            ):
                with self.assertRaises(InputValidationError) as raised:
                    collect_caller_provenance("join_per_sample")

        self.assertEqual(raised.exception.code, "CALLER_VERSION_UNAVAILABLE")

    def test_validate_input_files_reports_missing_and_empty_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            reference_path = project_root / manifest["inputs"]["reference_fasta"]
            reference_path.parent.mkdir(parents=True, exist_ok=True)
            reference_path.touch()

            with self.assertRaisesRegex(
                ValueError,
                "inputs.reference_fasta is empty",
            ):
                validate_input_files(manifest, project_root=project_root)

    def test_validate_input_files_reports_invalid_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            self._write_input_fixtures(project_root, manifest)

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=subprocess.CalledProcessError(
                    1,
                    ["samtools", "quickcheck"],
                    stderr="truncated alignment",
                ),
            ):
                with self.assertRaises(InputValidationError) as raised:
                    validate_input_files(manifest, project_root=project_root)
            self.assertEqual(raised.exception.code, "ALIGNMENT_INVALID")
            self.assertEqual(
                raised.exception.context["detail"],
                "truncated alignment",
            )

    def test_validate_input_files_reports_invalid_alignment_index(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._base_manifest()
            self._write_input_fixtures(project_root, manifest)
            index_error = subprocess.CalledProcessError(
                1,
                ["samtools", "idxstats"],
                stderr="failed to load index",
            )
            header = subprocess.CompletedProcess(
                args=["samtools", "view", "-H"],
                returncode=0,
                stdout="@SQ\tSN:chr1\tLN:1\n@RG\tID:rg1\tSM:NA12878\n",
                stderr="",
            )

            with patch(
                "snp_pipeline.run_caller.subprocess.run",
                side_effect=[None, header, index_error],
            ):
                with self.assertRaises(InputValidationError) as raised:
                    validate_input_files(manifest, project_root=project_root)
            self.assertEqual(
                raised.exception.code,
                "ALIGNMENT_INDEX_INVALID",
            )
            self.assertEqual(
                raised.exception.context["detail"],
                "failed to load index",
            )

    def test_validate_output_bundle_requires_vcf_and_index(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            ensure_output_bundle(output_dir)

            with self.assertRaisesRegex(ValueError, "raw.vcf.gz is missing"):
                validate_output_bundle(output_dir)

            (output_dir / "raw.vcf.gz").write_text("vcf\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "raw.vcf.gz.tbi is missing"):
                validate_output_bundle(output_dir)

    def test_validate_output_bundle_checks_vcf_and_optional_gvcf(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            ensure_output_bundle(output_dir)
            for name in (
                "raw.vcf.gz",
                "raw.vcf.gz.tbi",
                "normalized.vcf.gz",
                "normalized.vcf.gz.tbi",
                "raw.g.vcf.gz",
                "raw.g.vcf.gz.tbi",
            ):
                (output_dir / name).write_text("fixture\n", encoding="utf-8")

            with patch("snp_pipeline.run_caller.subprocess.run") as subprocess_run:
                validate_output_bundle(output_dir)

            self.assertEqual(subprocess_run.call_count, 6)
            subprocess_run.assert_any_call(
                [
                    "bcftools",
                    "view",
                    "--header-only",
                    str(output_dir / "raw.vcf.gz"),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            subprocess_run.assert_any_call(
                ["tabix", "--list-chroms", str(output_dir / "raw.vcf.gz")],
                check=True,
                capture_output=True,
                text=True,
            )

    def test_main_records_input_file_validation_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )

            exit_code = main(
                [
                    "--caller",
                    "freebayes",
                    "--manifest",
                    str(manifest_path),
                    "--output-dir",
                    str(output_dir),
                ]
            )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(exit_code, 2)
            self.assertEqual(payload["stage"], "input_validation")
            self.assertEqual(payload["error_type"], "InputValidationError")
            self.assertEqual(payload["error_code"], "INPUT_FILE_MISSING")
            self.assertIn("is missing", payload["message"])

    def test_main_reuses_complete_matching_run_without_starting_caller(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest = self._base_manifest()
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(manifest),
                encoding="utf-8",
            )
            caller_provenance = {
                "caller_version": "test",
                "container_image": "test-image",
                "container_image_id": "sha256:test-id",
                "container_image_digest": "sha256:test-digest",
            }
            command = ["caller-command"]
            fingerprint, _payload = build_execution_fingerprint(
                manifest=manifest,
                input_provenance={},
                caller_provenance=caller_provenance,
                command=command,
            )
            ensure_output_bundle(output_dir)
            (output_dir / "raw.vcf.gz").write_text("vcf\n", encoding="utf-8")
            (output_dir / "raw.vcf.gz.tbi").write_text(
                "index\n",
                encoding="utf-8",
            )
            (output_dir / "normalized.vcf.gz").write_text(
                "normalized\n",
                encoding="utf-8",
            )
            (output_dir / "normalized.vcf.gz.tbi").write_text(
                "index\n",
                encoding="utf-8",
            )
            (output_dir / "run_metadata.json").write_text(
                json.dumps({"execution_fingerprint": fingerprint}),
                encoding="utf-8",
            )
            (output_dir / "exit_status.json").write_text(
                json.dumps({"success": True, "exit_code": 0}),
                encoding="utf-8",
            )

            with (
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value=caller_provenance,
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=command,
                ),
                patch("snp_pipeline.run_caller.subprocess.run"),
                patch("snp_pipeline.run_caller.subprocess.Popen") as popen,
            ):
                exit_code = main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            self.assertEqual(exit_code, 0)
            popen.assert_not_called()

    def test_main_records_output_validation_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )

            process = unittest.mock.Mock()
            process.pid = 123
            process.returncode = 0
            process.poll.return_value = 0

            with (
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["caller-command"],
                ),
                patch("snp_pipeline.run_caller.subprocess.Popen", return_value=process),
                patch("snp_pipeline.run_caller._read_process_tree_usage", return_value=(0, {})),
            ):
                exit_code = main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            metadata = json.loads((output_dir / "run_metadata.json").read_text())
            self.assertEqual(exit_code, 1)
            self.assertEqual(payload["stage"], "output_validation")
            self.assertEqual(payload["error_type"], "OutputValidationError")
            self.assertEqual(payload["error_code"], "OUTPUT_FILE_MISSING")
            self.assertIn("raw.vcf.gz is missing", payload["message"])
            self.assertEqual(metadata["reference_build"], "GRCh38")
            self.assertEqual(metadata["declared_threads"], 8)
            self.assertEqual(metadata["declared_memory_gb"], 16)
            self.assertEqual(metadata["executed_command"], ["caller-command"])
            self.assertEqual(
                metadata["output_checksum_policy"],
                {"algorithm": "md5", "enabled": False},
            )
            self.assertEqual(metadata["outputs"], {})

    def test_main_records_normalization_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )

            process = unittest.mock.Mock()
            process.pid = 123
            process.returncode = 0
            process.poll.return_value = 0
            error = NormalizationError(
                "Reference allele mismatch.",
                code="NORMALIZATION_COMMAND_FAILED",
                context={"path": "raw.vcf.gz"},
            )

            with (
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["caller-command"],
                ),
                patch("snp_pipeline.run_caller.subprocess.Popen", return_value=process),
                patch("snp_pipeline.run_caller._read_process_tree_usage", return_value=(0, {})),
                patch("snp_pipeline.run_caller.index_raw_vcf_if_present"),
                patch("snp_pipeline.run_caller._validate_variant_output"),
                patch(
                    "snp_pipeline.run_caller.normalize_raw_vcf",
                    side_effect=error,
                ),
            ):
                exit_code = main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(exit_code, 1)
            self.assertEqual(payload["stage"], "normalization")
            self.assertEqual(payload["error_type"], "NormalizationError")
            self.assertEqual(
                payload["error_code"],
                "NORMALIZATION_COMMAND_FAILED",
            )

    def test_main_records_manifest_loading_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir) / "results"

            exit_code = main(
                [
                    "--caller",
                    "freebayes",
                    "--manifest",
                    str(Path(temp_dir) / "missing.yaml"),
                    "--output-dir",
                    str(output_dir),
                ]
            )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(exit_code, 2)
            self.assertEqual(payload["stage"], "input_validation")
            self.assertIn("Configuration file not found", payload["message"])

    def test_main_records_process_start_failure(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )

            with (
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["missing-command"],
                ),
                patch(
                    "snp_pipeline.run_caller.subprocess.Popen",
                    side_effect=FileNotFoundError("missing executable"),
                ),
            ):
                exit_code = main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(exit_code, 1)
            self.assertEqual(payload["stage"], "caller_start")
            self.assertEqual(payload["error_type"], "CallerExecutionError")
            self.assertEqual(payload["error_code"], "CALLER_START_FAILED")
            self.assertIn("missing executable", payload["message"])

    def test_main_records_nonzero_caller_exit(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )
            process = unittest.mock.Mock()
            process.pid = 123
            process.returncode = 7
            process.poll.return_value = 7

            with (
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["caller-command"],
                ),
                patch("snp_pipeline.run_caller.subprocess.Popen", return_value=process),
                patch(
                    "snp_pipeline.run_caller._read_process_tree_usage",
                    return_value=(0, {}),
                ),
            ):
                exit_code = main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            payload = json.loads((output_dir / "exit_status.json").read_text())
            self.assertEqual(exit_code, 7)
            self.assertEqual(payload["error_type"], "CallerExecutionError")
            self.assertEqual(payload["error_code"], "CALLER_EXIT_NONZERO")
            self.assertEqual(payload["context"]["return_code"], 7)

    def _run_main_capturing_deepvariant_environment(
        self,
        *,
        environment: dict,
    ) -> dict:
        """Start main() for DeepVariant and return the caller's environment.

        Popen is made to fail immediately: the environment is built before the
        process starts, so it can be read off the call without a container,
        a reference or any data on disk.
        """
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest = self._base_manifest("deepvariant")
            manifest["params"]["model_type"] = "WGS"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(manifest),
                encoding="utf-8",
            )

            with (
                patch.dict(os.environ, environment, clear=True),
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                        "container_image_id": "sha256:test-id",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["missing-command"],
                ),
                patch(
                    "snp_pipeline.run_caller.subprocess.Popen",
                    side_effect=FileNotFoundError("missing executable"),
                ) as popen,
            ):
                main(
                    [
                        "--caller",
                        "deepvariant",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            popen.assert_called_once()
            return popen.call_args.kwargs["env"]

    def test_main_exports_declared_threads_as_deepvariant_cpus(self) -> None:
        caller_environment = self._run_main_capturing_deepvariant_environment(
            environment={},
        )

        # The manifest declares 8 threads and --num_shards=8 follows from it;
        # without this the container is capped at one CPU and the declared
        # resources recorded in provenance are not what ran.
        self.assertEqual(caller_environment["DEEPVARIANT_CPUS"], "8")
        # A cgroup memory limit above physical memory does not bind, and it
        # would widen an OOM kill from the container to the whole machine.
        self.assertNotIn("DEEPVARIANT_MEMORY_GB", caller_environment)

    def test_main_does_not_override_explicit_deepvariant_cpus(self) -> None:
        # A concurrency budget knows how many jobs share the machine; a
        # single run's manifest does not, so the environment wins.
        caller_environment = self._run_main_capturing_deepvariant_environment(
            environment={"DEEPVARIANT_CPUS": "2"},
        )

        self.assertEqual(caller_environment["DEEPVARIANT_CPUS"], "2")

    def test_main_leaves_deepvariant_cpus_unset_for_other_callers(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(
                yaml.safe_dump(self._base_manifest()),
                encoding="utf-8",
            )

            with (
                patch.dict(os.environ, {}, clear=True),
                patch(
                    "snp_pipeline.run_caller.validate_input_files",
                    return_value=[],
                ),
                patch(
                    "snp_pipeline.run_caller.collect_input_provenance",
                    return_value={},
                ),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance",
                    return_value={
                        "caller_version": "test",
                        "container_image": "test-image",
                    },
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["missing-command"],
                ),
                patch(
                    "snp_pipeline.run_caller.subprocess.Popen",
                    side_effect=FileNotFoundError("missing executable"),
                ) as popen,
            ):
                main(
                    [
                        "--caller",
                        "freebayes",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )

            self.assertNotIn("DEEPVARIANT_CPUS", popen.call_args.kwargs["env"])


if __name__ == "__main__":
    unittest.main()
