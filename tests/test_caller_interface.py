import hashlib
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
    caller_input_files,
    ensure_output_bundle,
    pop_var_caller_stage_options,
    reads_repeat_catalog,
    validate_manifest,
    with_pop_var_caller_parameters,
    write_exit_status,
)
from snp_pipeline.pop_var_caller_cli import FIT_THREADS
from snp_pipeline.errors import (
    InputValidationError,
    NormalizationError,
    OutputValidationError,
)
from snp_pipeline.toolkit_scripts import caller_wrapper
from snp_pipeline.run_caller import (
    _wait_for_process,
    build_configuration_provenance,
    build_contig_compatibility_report,
    build_execution_fingerprint,
    collect_caller_provenance,
    collect_input_provenance,
    collect_output_metadata,
    pop_var_caller_parameter_source,
    read_pop_var_caller_stage_timings,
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


# Each run stage's --help, captured from the binary the toolkit follows, and
# from a87ce7b6, which has the subcommands but not their current options.
PVC_HELP_FIXTURES = Path(__file__).parent / "fixtures" / "pvc_help"
A87CE7B6_HELP_FIXTURES = Path(__file__).parent / "fixtures" / "pvc_help_a87ce7b6"

# What pvc --help lists (04077a95), as far as the toolkit asks.
PVC_SUBCOMMANDS = (
    "repeat-catalog",
    "call-from-alignments",
    "generate-psps",
    "estimate-parameters",
    "call-from-psps",
    "dev",
)


class CallerInterfaceTests(unittest.TestCase):
    def setUp(self) -> None:
        # run_caller.main() reserves a caller slot under results/.caller_slots/
        # in the working directory, the study root it assumes it runs from,
        # against the budget its machine configuration declares. Each test gets
        # an empty study of its own, so none writes into this checkout, with a
        # budget of its own, so none depends on the cores and memory of the
        # machine that runs it.
        study = tempfile.TemporaryDirectory()
        self.addCleanup(study.cleanup)
        previous = Path.cwd()
        os.chdir(study.name)
        self.addCleanup(os.chdir, previous)
        environment = patch.dict(os.environ)
        environment.start()
        self.addCleanup(environment.stop)
        os.environ.pop("SNP_PIPELINE_CONFIG", None)
        Path("config").mkdir()
        Path("config/machine.local.yaml").write_text(
            "machine:\n  id: fixture\nexecution:\n  max_threads: 64\n  max_memory_gb: 512\n",
            encoding="utf-8",
        )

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
            "repeat_catalog": "catalog fixture\n",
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
            intermediate_dir = output_dir / "intermediate" / "psp"
            intermediate_dir.mkdir(parents=True)
            (intermediate_dir / "NA12878.psp").write_bytes(b"psp-data")

            outputs = collect_output_metadata(
                output_dir,
                calculate_checksums=False,
            )

            self.assertEqual(outputs["raw.vcf.gz"]["size_bytes"], 3)
            self.assertEqual(outputs["normalized.vcf.gz"]["size_bytes"], 10)
            self.assertEqual(
                outputs["intermediate/psp/NA12878.psp"],
                {
                    "path": "intermediate/psp/NA12878.psp",
                    "size_bytes": 8,
                },
            )
            self.assertNotIn("checksum", outputs["raw.vcf.gz"])
            self.assertNotIn("raw.g.vcf.gz", outputs)

    def test_collect_output_metadata_calculates_md5_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            (output_dir / "raw.vcf.gz").write_bytes(b"vcf")
            intermediate_dir = output_dir / "intermediate" / "psp"
            intermediate_dir.mkdir(parents=True)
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
            self.assertNotIn("checksum", outputs["intermediate/psp/NA12878.psp"])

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

    def test_the_whole_caller_budget_records_its_owner(self) -> None:
        """The whole-budget mode of the caller slots, held by this process."""
        from snp_pipeline.caller_slots import reserve_whole_caller_budget

        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)

            with reserve_whole_caller_budget(project_root, label="owner test") as slot:
                payload = json.loads(slot.path.read_text(encoding="utf-8"))
                self.assertEqual(payload["pid"], os.getpid())
                self.assertEqual(payload["mode"], "exclusive")
                self.assertTrue(payload["admitted"])
                self.assertGreaterEqual(slot.wait_seconds, 0)
                self.assertEqual(slot.path.parent, project_root / "results" / ".caller_slots")
            self.assertFalse(slot.path.exists())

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

    def _pop_var_caller_manifest(self) -> dict:
        manifest = self._base_manifest("pop_var_caller")
        manifest["inputs"]["repeat_catalog"] = "data/catalogs/ref.fa.repeats.parquet"
        manifest["caller_args"] = []
        return manifest

    def test_build_command_for_pop_var_caller_walks_fits_and_calls(self) -> None:
        manifest = self._pop_var_caller_manifest()
        output_dir = Path("results/run/pop_var_caller/NA12878")

        command = build_caller_command(manifest, output_dir)

        self.assertEqual(command[0], str(caller_wrapper("pop_var_caller").path))
        self.assertEqual(
            command[1:],
            [
                "run-pipeline",
                "--reference",
                "/workspace/source/reference/ref.fa",
                # The declared index, which need not sit beside the FASTA.
                "--fai",
                "/workspace/source/reference/ref.fa.fai",
                # Always named, never left to pvc's default beside the FASTA.
                "--catalog",
                "/workspace/data/catalogs/ref.fa.repeats.parquet",
                "--alignment",
                "/workspace/source/bam/sample.bam",
                # The psp, the fitted parameters and the stage timings.
                "--work-dir",
                "/workspace/results/run/pop_var_caller/NA12878/intermediate",
                "--output-vcf",
                "/workspace/results/run/pop_var_caller/NA12878/raw.vcf.gz",
                "--threads",
                "8",
                # With no params.parameters, the run calls with pvc's defaults:
                # a fit of one whole-genome sample takes about 40-60 h.
                "--defaults",
            ],
        )

    def test_pop_var_caller_requires_a_repeat_catalog(self) -> None:
        manifest = self._pop_var_caller_manifest()
        del manifest["inputs"]["repeat_catalog"]

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CATALOG_MISSING")
        self.assertIn("snp_pipeline.repeat_catalog --reference", str(raised.exception))

    def test_the_repeat_catalog_is_a_repository_relative_path(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["inputs"]["repeat_catalog"] = "/abs/ref.repeats.parquet"

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(raised.exception.code, "MANIFEST_PATH_UNSAFE")

    def test_the_models_numbers_come_from_a_fit_defaults_or_a_file(self) -> None:
        output_dir = Path("results/run/pop_var_caller/NA12878")
        for value, expected in (
            ("fit", ["--fit"]),
            ("defaults", ["--defaults"]),
            ("data/fits/cohort.toml", ["--parameters", "/workspace/data/fits/cohort.toml"]),
        ):
            with self.subTest(value=value):
                manifest = self._pop_var_caller_manifest()
                manifest["params"]["parameters"] = value

                command = build_caller_command(manifest, output_dir)

                modes = [arg for arg in command if arg in ("--fit", "--defaults", "--parameters")]
                self.assertEqual(modes, expected[:1])
                at = command.index(expected[0])
                self.assertEqual(command[at : at + len(expected)], expected)

    def test_a_parameters_source_that_is_not_fit_defaults_or_a_safe_path_is_refused(self) -> None:
        for value in ("", "/abs/fit.toml", "../fit.toml", 3, True):
            with self.subTest(value=value):
                manifest = self._pop_var_caller_manifest()
                manifest["params"]["parameters"] = value

                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)

                self.assertIn(
                    raised.exception.code,
                    {"POP_VAR_CALLER_PARAMETERS_INVALID", "MANIFEST_PATH_UNSAFE"},
                )

    def test_a_parameters_file_is_an_input_of_the_run(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameters"] = "data/fits/cohort.toml"

        self.assertEqual(
            caller_input_files(manifest), {"parameters_file": "data/fits/cohort.toml"}
        )
        manifest["params"]["parameters"] = "fit"
        self.assertEqual(caller_input_files(manifest), {})
        self.assertEqual(caller_input_files(self._base_manifest()), {})

    def test_the_psp_is_kept_unless_the_manifest_says_otherwise(self) -> None:
        output_dir = Path("results/run/pop_var_caller/NA12878")
        manifest = self._pop_var_caller_manifest()
        self.assertNotIn("--discard-psp", build_caller_command(manifest, output_dir))

        manifest["params"]["keep_psp"] = False
        self.assertIn("--discard-psp", build_caller_command(manifest, output_dir))

        manifest["params"]["keep_psp"] = "no"
        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)
        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_KEEP_PSP_INVALID")

    def test_a_binary_pin_must_be_a_sha256(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["binary_sha256"] = "f" * 64
        validate_manifest(manifest)

        manifest["params"]["binary_sha256"] = "F" * 64
        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)
        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_BINARY_PIN_INVALID")

    def test_pop_var_caller_walks_the_intervals_contigs_and_restricts_to_the_intervals(
        self,
    ) -> None:
        """The wrapper walks the contigs the BED names whole and keeps the
        records starting inside it; the command only names the BED."""
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameters"] = "fit"
        manifest["caller_args"] = [
            "--walk-arg", "--max-depth", "--walk-arg", "500",
            "--fit-arg", "--skip-contamination",
            "--min-site-quality", "0",
        ]
        manifest["inputs"]["intervals_bed"] = "config/intervals/regions.bed"

        command = build_caller_command(manifest, Path("results/run/pop_var_caller/NA12878"))

        regions = command.index("--regions")
        self.assertEqual(command[regions + 1], "/workspace/config/intervals/regions.bed")
        # caller_args are the wrapper's, after its own options.
        self.assertEqual(command[-len(manifest["caller_args"]) :], manifest["caller_args"])

    def test_caller_args_may_not_restate_what_the_manifest_decides(self) -> None:
        for argument in (
            "--threads", "--regions", "--catalog", "--fit", "--defaults", "--parameters",
            "--work-dir", "--output-vcf", "--discard-psp", "--reference", "--alignment",
        ):
            with self.subTest(argument=argument):
                manifest = self._pop_var_caller_manifest()
                manifest["caller_args"] = [argument, "x"]

                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)

                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CALLER_ARG_RESERVED")

    def test_a_pass_through_must_be_two_items_and_may_not_restate_its_stage(self) -> None:
        """The wrapper reads --walk-arg/--fit-arg as two words: a joined or
        dangling one is refused, and so is a value that restates what the
        wrapper hands that stage."""
        cases = {
            ("--walk-arg=--max-depth", "500"): "POP_VAR_CALLER_CALLER_ARG_INVALID",
            ("--fit-arg=--skip-contamination",): "POP_VAR_CALLER_CALLER_ARG_INVALID",
            ("--min-site-quality", "0", "--walk-arg"): "POP_VAR_CALLER_CALLER_ARG_INVALID",
            ("--fit-arg",): "POP_VAR_CALLER_CALLER_ARG_INVALID",
            ("--walk-arg", "--regions", "--walk-arg", "x"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--walk-arg", "--output-dir=x"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--walk-arg", "--alignment"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--fit-arg", "--psp"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--fit-arg", "--output=x.toml"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--output", "x.vcf.gz"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--output=x.vcf.gz",): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--fai", "x.fai"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            # Each stage's log is the wrapper's to place, and it removes an
            # earlier attempt's call itself.
            ("--log", "x.log"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--force",): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--fit-arg", "--log=x.log"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            # The call's scratch stays beside its VCF, where a killed call's is found.
            ("--tmp-dir", "/tmp"): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            ("--tmp-dir=/tmp",): "POP_VAR_CALLER_CALLER_ARG_RESERVED",
            # Walk-only options are the walk's: the fit takes none either.
            ("--fit-arg", "--min-copies=9,6,6,6,5,4"): "POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS",
            ("--fit-arg", "--generic-path-only"): "POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS",
        }
        for arguments, code in cases.items():
            with self.subTest(arguments=arguments):
                manifest = self._pop_var_caller_manifest()
                manifest["params"]["parameters"] = "fit"
                manifest["caller_args"] = list(arguments)

                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)

                self.assertEqual(raised.exception.code, code)

    def test_a_reserved_argument_s_refusal_says_whose_it_is(self) -> None:
        """What the manifest decides is set there; what the wrapper decides
        (--log, --force, --tmp-dir) is not configurable, and says so."""
        for argument, says in (
            ("--threads", "(resources.threads)"),
            ("--log", "each stage's log stays in intermediate/ (--log)"),
            ("--force", "removed before a stage replaces them (--force)"),
            ("--tmp-dir", "scratch stays beside its VCF (--tmp-dir)"),
        ):
            with self.subTest(argument=argument):
                manifest = self._pop_var_caller_manifest()
                manifest["caller_args"] = [argument, "x"]
                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)
                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CALLER_ARG_RESERVED")
                self.assertIn(f"caller_args {argument} names an option", str(raised.exception))
                self.assertIn(says, str(raised.exception))
                self.assertIn("not configurable", str(raised.exception))

    def test_fit_arguments_without_a_fit_are_refused(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["caller_args"] = ["--fit-arg", "--skip-contamination"]

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_FIT_ARGS_WITHOUT_FIT")

    def test_what_a_repeat_is_is_the_walk_s_alone(self) -> None:
        """call-from-psps reads the criteria from the psps (04077a95) and takes none."""
        manifest = self._pop_var_caller_manifest()
        manifest["caller_args"] = [
            "--walk-arg", "--min-copies", "--walk-arg", "9,6,6,6,5,4",
            "--walk-arg", "--max-str-bundle-len=0", "--walk-arg", "--call-satellites",
        ]
        validate_manifest(manifest)

        for call in (["--min-copies", "9,6,6,6,5,4"], ["--max-str-len=90"],
                     ["--max-str-bundle-len", "0"], ["--call-satellites"],
                     ["--generic-path-only"]):
            with self.subTest(call=call):
                manifest["caller_args"] = call
                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)
                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS")
                self.assertIn("generate-psps option", str(raised.exception))

    def test_an_option_of_an_earlier_pvc_command_line_is_refused_naming_its_replacement(
        self,
    ) -> None:
        cases = {
            ("--paralog-fdr", "0"): "--hidden-dup-fdr",
            ("--paralog-filter-tag",): "--hidden-dup-tag",
            ("--max-cohort-locus-span=150",): "--max-locus-span",
            ("--max-read-group-depth", "800"): "--max-depth",
            ("--cohort-locus-builder-regions-len", "1"): "--locus-builder-regions-len",
            ("--max-candidate-alleles", "4"): "--max-generic-alleles",
            ("--walk-arg", "--max-reads-per-position"): "--max-depth",
            ("--fit-arg", "--str-param-estimates-at-once", "--fit-arg", "2"): "--threads",
        }
        for arguments, replacement in cases.items():
            with self.subTest(arguments=arguments):
                manifest = self._pop_var_caller_manifest()
                manifest["params"]["parameters"] = "fit"
                manifest["caller_args"] = list(arguments)
                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)
                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CALLER_ARG_RETIRED")
                self.assertIn(replacement, str(raised.exception))
        # The call keeps --max-reads-per-position, as a Developer option.
        manifest = self._pop_var_caller_manifest()
        manifest["caller_args"] = ["--max-reads-per-position", "500"]
        validate_manifest(manifest)

    def test_a_fit_may_not_run_on_more_threads_than_the_run_has(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameters"] = "fit"
        manifest["caller_args"] = ["--fit-arg", "--threads", "--fit-arg", "8"]
        validate_manifest(manifest)

        for value in ("9", "0"):
            manifest["caller_args"][-1] = value
            with self.assertRaises(InputValidationError) as raised:
                validate_manifest(manifest)
            self.assertEqual(raised.exception.code, "POP_VAR_CALLER_FIT_THREADS_INVALID")

    def test_a_fitting_run_hands_the_wrapper_fit_and_its_fit_arguments(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameters"] = "fit"
        manifest["caller_args"] = ["--fit-arg", "--skip-contamination"]

        command = build_caller_command(manifest, Path("results/run/pop_var_caller/NA12878"))

        self.assertIn("--fit", command)
        self.assertNotIn("--defaults", command)
        self.assertEqual(command[command.index("--threads") + 1], "8")
        self.assertEqual(command[-2:], ["--fit-arg", "--skip-contamination"])

    def test_a_generic_path_only_run_needs_names_and_is_handed_no_catalog(self) -> None:
        """One rule: a run that reads no catalog names none, so none is recorded,
        hashed or fingerprinted."""
        output_dir = Path("results/run/pop_var_caller/NA12878")
        manifest = self._pop_var_caller_manifest()
        manifest["caller_args"] = ["--walk-arg", "--generic-path-only"]
        self.assertIn("--catalog", build_caller_command(self._pop_var_caller_manifest(), output_dir))
        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)
        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_GENERIC_PATH_ONLY_CATALOG")
        self.assertIn("leave inputs.repeat_catalog out", str(raised.exception))

        manifest["inputs"].pop("repeat_catalog")
        validate_manifest(manifest)
        self.assertNotIn("--catalog", build_caller_command(manifest, output_dir))

        manifest["caller_args"] = []
        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)
        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CATALOG_MISSING")

    def test_whether_a_run_reads_the_repeat_catalog_is_one_rule(self) -> None:
        self.assertTrue(reads_repeat_catalog("pop_var_caller", []))
        self.assertTrue(reads_repeat_catalog("pop_var_caller", ["--walk-arg", "--call-satellites"]))
        self.assertFalse(
            reads_repeat_catalog("pop_var_caller", ["--walk-arg", "--generic-path-only"])
        )
        # Not the call's: only the walk's --generic-path-only decides (and the
        # call's is refused).
        with self.assertRaises(InputValidationError):
            reads_repeat_catalog("pop_var_caller", ["--generic-path-only"])
        for caller in ("freebayes", "gatk", "deepvariant"):
            self.assertFalse(reads_repeat_catalog(caller, ["--walk-arg", "--x"]))

    def test_a_flag_of_the_walk_given_a_value_is_refused(self) -> None:
        """pvc takes --generic-path-only and --call-satellites with no value:
        ``=false`` would read as the flag here and be refused by pvc."""
        for argument in ("--generic-path-only=false", "--generic-path-only=true",
                         "--call-satellites=false"):
            with self.subTest(argument=argument):
                manifest = self._pop_var_caller_manifest()
                manifest["inputs"].pop("repeat_catalog")
                manifest["caller_args"] = ["--walk-arg", argument]
                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)
                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_WALK_FLAG_WITH_VALUE")
                self.assertIn(argument, str(raised.exception))

    def test_generic_path_only_with_what_pvc_refuses_beside_it_is_refused(self) -> None:
        for other in (["--call-satellites"], ["--min-copies", "8,6,6,6,5,4"],
                      ["--max-str-bundle-len=100"]):
            with self.subTest(other=other):
                manifest = self._pop_var_caller_manifest()
                manifest["caller_args"] = [
                    word for argument in ("--generic-path-only", *other)
                    for word in ("--walk-arg", argument)
                ]
                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)
                self.assertEqual(
                    raised.exception.code, "POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT"
                )

    def test_an_unknown_params_key_is_refused(self) -> None:
        """A misspelt parameters must not leave the run on its defaults."""
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameter"] = "fit"

        with self.assertRaises(InputValidationError) as raised:
            validate_manifest(manifest)

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_PARAMS_UNKNOWN")
        self.assertEqual(raised.exception.context["unknown"], ["parameter"])
        # The common interface's keys every manifest writer fills are not unknown.
        manifest = self._pop_var_caller_manifest()
        manifest["params"].update(
            {"model_type": None, "emit_gvcf": False, "min_base_quality": None,
             "min_mapping_quality": None}
        )
        validate_manifest(manifest)

    def test_a_manifest_writer_states_the_parameter_source(self) -> None:
        self.assertEqual(
            with_pop_var_caller_parameters({"keep_psp": True}),
            {"keep_psp": True, "parameters": "defaults"},
        )
        self.assertEqual(
            with_pop_var_caller_parameters({"parameters": "fit"}), {"parameters": "fit"}
        )

    def test_caller_args_of_the_retired_command_line_are_refused(self) -> None:
        for argument in ("--pileup-arg", "--pileup-over-contigs", "--psp", "--psp-dir"):
            with self.subTest(argument=argument):
                manifest = self._pop_var_caller_manifest()
                manifest["caller_args"] = [argument, "x"]

                with self.assertRaises(InputValidationError) as raised:
                    validate_manifest(manifest)

                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CALLER_ARG_RETIRED")
                self.assertIn("--walk-arg", str(raised.exception))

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
                # A header's bytes kept, whatever their encoding.
                errors="surrogateescape",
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

    def _stub_pvc(
        self,
        root: Path,
        *,
        subcommands: tuple[str, ...] = PVC_SUBCOMMANDS,
        stage_help: Path = PVC_HELP_FIXTURES,
    ) -> Path:
        """A checkout whose target/release/pvc answers --help, --version and each
        stage's --help (from ``stage_help``, a help fixture directory) as pvc does."""
        checkout = root / "pop_var_caller"
        binary = checkout / "target" / "release" / "pvc"
        binary.parent.mkdir(parents=True)
        commands = "".join(f"  {name}  does {name}\\n" for name in subcommands)
        binary.write_text(
            "#!/usr/bin/env bash\n"
            'case "$1" in\n'
            f'  --help) printf "Usage: pvc <COMMAND>\\n\\nCommands:\\n{commands}\\n" ;;\n'
            '  --version) echo "pvc 0.1.0" ;;\n'
            f'  *) [[ "${{2:-}}" == --help ]] && cat "{stage_help}/$1.txt" ;;\n'
            "esac\n",
            encoding="utf-8",
        )
        binary.chmod(0o755)
        return checkout

    def _pop_var_caller_environment(self, checkout: Path) -> dict[str, str]:
        return {
            "SNP_PIPELINE_CALLER_VERSION": "a" * 40,
            "SNP_PIPELINE_CALLER_TREE_DIRTY": "true",
            "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR": str(checkout),
            "SNP_PIPELINE_CONTAINER_IMAGE": "image:tag",
            "SNP_PIPELINE_CONTAINER_IMAGE_ID": "sha256:id",
            "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:digest",
        }

    def test_collect_pop_var_caller_provenance_names_the_commit_and_the_binary(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = self._stub_pvc(Path(temp_dir))
            binary = checkout / "target" / "release" / "pvc"
            with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                provenance = collect_caller_provenance("pop_var_caller")

            self.assertEqual(provenance["caller_version"], "a" * 40)
            self.assertIs(provenance["caller_tree_dirty"], True)
            self.assertEqual(provenance["caller_binary"], str(binary))
            self.assertEqual(
                provenance["caller_binary_sha256"],
                hashlib.sha256(binary.read_bytes()).hexdigest(),
            )
            self.assertEqual(provenance["caller_binary_version"], "pvc 0.1.0")
            self.assertEqual(provenance["container_image_id"], "sha256:id")

    def test_a_pvc_without_the_current_subcommands_is_refused_naming_the_build(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = self._stub_pvc(Path(temp_dir), subcommands=("pileup", "var-calling"))
            with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                with self.assertRaises(InputValidationError) as raised:
                    collect_caller_provenance("pop_var_caller")

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CLI_OUTDATED")
        self.assertIn("generate-psps", str(raised.exception))
        self.assertIn("cargo build --release", str(raised.exception))

    def test_a_checkout_without_pvc_is_refused_naming_the_build(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = Path(temp_dir) / "pop_var_caller"
            checkout.mkdir()
            with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                with self.assertRaises(InputValidationError) as raised:
                    collect_caller_provenance("pop_var_caller")

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_BINARY_MISSING")
        self.assertIn("cargo build --release", str(raised.exception))

    def _run_pop_var_caller_main(self, *, manifest: dict, provenance: dict, popen) -> tuple[int, dict]:
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            output_dir = temp_path / "results"
            manifest_path = temp_path / "manifest.yaml"
            manifest_path.write_text(yaml.safe_dump(manifest), encoding="utf-8")
            with (
                patch("snp_pipeline.run_caller.validate_input_files", return_value=[]),
                patch("snp_pipeline.run_caller.collect_input_provenance", return_value={}),
                patch(
                    "snp_pipeline.run_caller.collect_caller_provenance", return_value=provenance
                ),
                patch(
                    "snp_pipeline.run_caller.build_caller_command",
                    return_value=["caller-command"],
                ),
                patch("snp_pipeline.run_caller.subprocess.Popen", side_effect=popen) as started,
                patch(
                    "snp_pipeline.run_caller._read_process_tree_usage",
                    return_value=(0, {}),
                ),
            ):
                exit_code = main(
                    [
                        "--caller",
                        "pop_var_caller",
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ]
                )
            payload = json.loads((output_dir / "exit_status.json").read_text())
            payload["popen_calls"] = started.call_count
            metadata = output_dir / "run_metadata.json"
            payload["run_metadata"] = json.loads(metadata.read_text()) if metadata.is_file() else None
            return exit_code, payload

    def test_main_refuses_a_pvc_other_than_the_pinned_one_before_running(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["binary_sha256"] = "b" * 64

        exit_code, payload = self._run_pop_var_caller_main(
            manifest=manifest,
            provenance={
                "caller_version": "test",
                "caller_binary": "/opt/pop_var_caller/target/release/pvc",
                "caller_binary_sha256": "a" * 64,
                "container_image": "test-image",
            },
            popen=AssertionError("pvc ran"),
        )

        self.assertNotEqual(exit_code, 0)
        self.assertEqual(payload["error_code"], "POP_VAR_CALLER_BINARY_NOT_PINNED")
        self.assertEqual(payload["popen_calls"], 0)

    def test_main_refuses_a_run_whose_pvc_was_rebuilt_while_it_ran(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            binary = self._stub_pvc(Path(temp_dir)) / "target" / "release" / "pvc"
            process = unittest.mock.Mock()
            process.pid = 123
            process.returncode = 0
            process.poll.return_value = 0

            def rebuild_then_run(*_args, **_kwargs):
                binary.write_text("#!/usr/bin/env bash\necho rebuilt\n", encoding="utf-8")
                return process

            exit_code, payload = self._run_pop_var_caller_main(
                manifest=self._pop_var_caller_manifest(),
                provenance={
                    "caller_version": "test",
                    "caller_binary": str(binary),
                    "caller_binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                    "container_image": "test-image",
                },
                popen=rebuild_then_run,
            )

        self.assertNotEqual(exit_code, 0)
        self.assertEqual(payload["error_code"], "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN")

    def test_input_provenance_names_the_catalog_and_parameters_file_by_sha256(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._pop_var_caller_manifest()
            manifest["params"]["parameters"] = "data/fits/cohort.toml"
            self._write_input_fixtures(project_root, manifest)
            fit = project_root / "data" / "fits" / "cohort.toml"
            fit.parent.mkdir(parents=True)
            fit.write_text("fitted\n", encoding="utf-8")

            provenance = collect_input_provenance(manifest, project_root=project_root)

        catalog = provenance["repeat_catalog"]
        self.assertEqual(catalog["path"], "data/catalogs/ref.fa.repeats.parquet")
        self.assertEqual(catalog["sha256"], hashlib.sha256(b"catalog fixture\n").hexdigest())
        self.assertEqual(provenance["parameters_file"]["path"], "data/fits/cohort.toml")
        self.assertEqual(
            provenance["parameters_file"]["sha256"], hashlib.sha256(b"fitted\n").hexdigest()
        )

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


    # -- pop_var_caller: what a managed run records ---------------------------------

    def test_a_missing_parameters_file_is_refused_before_anything_runs(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            manifest = self._pop_var_caller_manifest()
            manifest["params"]["parameters"] = "data/fits/cohort.toml"
            self._write_input_fixtures(project_root, manifest)

            with patch("snp_pipeline.run_caller.subprocess.run") as subprocess_run:
                with self.assertRaisesRegex(ValueError, "parameters_file"):
                    validate_input_files(manifest, project_root=project_root)

            subprocess_run.assert_not_called()

    def test_the_stage_timings_are_read_as_the_wrapper_wrote_them(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            self.assertIsNone(read_pop_var_caller_stage_timings(output_dir))

            timings = output_dir / "intermediate" / "stage_timings.tsv"
            timings.parent.mkdir()
            timings.write_text("stage\tseconds\texit_code\n", encoding="utf-8")
            self.assertEqual(read_pop_var_caller_stage_timings(output_dir), [])

            # The last row is a stage killed while it recorded itself.
            timings.write_text(
                "stage\tseconds\texit_code\n"
                "generate-psps\t12.500\t0\n"
                "call-from-psps\t3.250\t2\n"
                "restrict-to-regions\t0.1",
                encoding="utf-8",
            )
            self.assertEqual(
                read_pop_var_caller_stage_timings(output_dir),
                [
                    {"stage": "generate-psps", "seconds": 12.5, "exit_code": 0},
                    {"stage": "call-from-psps", "seconds": 3.25, "exit_code": 2},
                ],
            )

    def test_the_parameter_source_is_recorded_with_the_file_s_sha256(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            output_dir = root / "results" / "run"
            manifest = self._pop_var_caller_manifest()

            self.assertEqual(
                pop_var_caller_parameter_source(manifest, output_dir=output_dir, project_root=root),
                {"source": "defaults"},
            )

            manifest["params"]["parameters"] = "fit"
            fitted = output_dir / "intermediate" / "parameters.toml"
            self.assertEqual(
                pop_var_caller_parameter_source(manifest, output_dir=output_dir, project_root=root),
                {"source": "fit", "path": str(fitted), "sha256": None},
            )
            fitted.parent.mkdir(parents=True)
            fitted.write_text("fitted\n", encoding="utf-8")
            self.assertEqual(
                pop_var_caller_parameter_source(
                    manifest, output_dir=output_dir, project_root=root
                )["sha256"],
                hashlib.sha256(b"fitted\n").hexdigest(),
            )

            manifest["params"]["parameters"] = "data/fits/cohort.toml"
            (root / "data" / "fits").mkdir(parents=True)
            (root / "data" / "fits" / "cohort.toml").write_text("file\n", encoding="utf-8")
            self.assertEqual(
                pop_var_caller_parameter_source(manifest, output_dir=output_dir, project_root=root),
                {
                    "source": "file",
                    "path": "data/fits/cohort.toml",
                    "sha256": hashlib.sha256(b"file\n").hexdigest(),
                },
            )

    def test_the_output_metadata_lists_the_parameters_a_run_wrote(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            output_dir = Path(temp_dir)
            intermediate = output_dir / "intermediate"
            (intermediate / "psp").mkdir(parents=True)
            for name in ("parameters.toml", "pvc_call_parameters.log", "pvc_calls.log",
                         "psp/S1.psp", "psp/S1.psp.log"):
                (intermediate / name).write_text(f"{name}\n", encoding="utf-8")

            outputs = collect_output_metadata(output_dir, calculate_checksums=False)

            self.assertTrue(
                {
                    "intermediate/parameters.toml",
                    # pvc's logs: the call's records the parameters it scored with.
                    "intermediate/pvc_call_parameters.log",
                    "intermediate/pvc_calls.log",
                    "intermediate/psp/S1.psp",
                    "intermediate/psp/S1.psp.log",
                }
                <= set(outputs)
            )

    def test_a_run_started_without_the_launcher_records_its_tree_as_unknown(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = self._stub_pvc(Path(temp_dir))
            environment = self._pop_var_caller_environment(checkout)
            del environment["SNP_PIPELINE_CALLER_TREE_DIRTY"]
            with patch.dict(os.environ, environment):
                os.environ.pop("SNP_PIPELINE_CALLER_TREE_DIRTY", None)
                provenance = collect_caller_provenance("pop_var_caller")

        self.assertIn("caller_tree_dirty", provenance)
        self.assertIsNone(provenance["caller_tree_dirty"])

    def test_a_run_records_the_source_of_its_parameters(self) -> None:
        process = unittest.mock.Mock()
        process.pid = 123
        process.returncode = 1
        process.poll.return_value = 1
        for parameters, expected in (
            (None, {"source": "defaults"}),
            ("fit", {"source": "fit", "sha256": None}),
        ):
            with self.subTest(parameters=parameters):
                manifest = self._pop_var_caller_manifest()
                if parameters is not None:
                    manifest["params"]["parameters"] = parameters

                _, payload = self._run_pop_var_caller_main(
                    manifest=manifest,
                    provenance={"caller_version": "test", "container_image": "test-image"},
                    popen=lambda *_args, **_kwargs: process,
                )

                recorded = payload["run_metadata"]["caller_parameters"]
                self.assertEqual({key: recorded[key] for key in expected}, expected)

    def test_a_pvc_whose_stages_lack_the_options_a_run_hands_them_is_refused(self) -> None:
        """a87ce7b6 has every subcommand a fitting run runs, but not --log nor the
        fit's --threads: refused before the walk, naming each stage."""
        manifest = self._pop_var_caller_manifest()
        manifest["params"]["parameters"] = "fit"
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = self._stub_pvc(
                Path(temp_dir),
                subcommands=("generate-psps", "estimate-parameters", "call-from-psps"),
                stage_help=A87CE7B6_HELP_FIXTURES,
            )
            with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                with self.assertRaises(InputValidationError) as raised:
                    collect_caller_provenance("pop_var_caller", manifest=manifest)

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_STAGE_OPTION_UNKNOWN")
        self.assertEqual(
            raised.exception.context["unknown"],
            {"estimate-parameters": ["--log", FIT_THREADS], "call-from-psps": ["--log"]},
        )
        self.assertIn("pvc estimate-parameters: --log, --threads", str(raised.exception))
        self.assertIn("cargo build --release", str(raised.exception))

    def test_pass_through_options_are_checked_against_their_stage_s_help(self) -> None:
        """What the static checks cannot know -- an option a stage does not have --
        is refused before the walk too, naming the stage and any replacement."""
        cases = (
            # generate-psps keeps its log beside each psp and has no --log.
            (["--walk-arg", "--log", "--walk-arg", "x.log"], {"generate-psps": ["--log"]}),
            # A walk option given to the call is refused statically; one the
            # call never had is refused here.
            (["--min-site-qual", "0"], {"call-from-psps": ["--min-site-qual"]}),
        )
        for caller_args, unknown in cases:
            with self.subTest(caller_args=caller_args):
                manifest = self._pop_var_caller_manifest()
                manifest["caller_args"] = caller_args
                validate_manifest(manifest)
                with tempfile.TemporaryDirectory() as temp_dir:
                    checkout = self._stub_pvc(Path(temp_dir))
                    with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                        with self.assertRaises(InputValidationError) as raised:
                            collect_caller_provenance("pop_var_caller", manifest=manifest)
                self.assertEqual(raised.exception.code, "POP_VAR_CALLER_STAGE_OPTION_UNKNOWN")
                self.assertEqual(raised.exception.context["unknown"], unknown)

    def test_a_generic_path_only_run_s_stages_are_checked_without_a_catalog(self) -> None:
        manifest = self._pop_var_caller_manifest()
        manifest["inputs"].pop("repeat_catalog")
        manifest["caller_args"] = ["--walk-arg", "--generic-path-only"]

        options = pop_var_caller_stage_options(manifest)

        self.assertEqual(list(options), [("generate-psps",), ("call-from-psps",)])
        self.assertTrue(all("--catalog" not in stage for stage in options.values()))
        self.assertIn("--generic-path-only", options[("generate-psps",)])

    def test_a_run_with_defaults_does_not_need_estimate_parameters(self) -> None:
        manifest = self._pop_var_caller_manifest()
        with tempfile.TemporaryDirectory() as temp_dir:
            checkout = self._stub_pvc(
                Path(temp_dir), subcommands=("generate-psps", "call-from-psps")
            )
            with patch.dict(os.environ, self._pop_var_caller_environment(checkout)):
                collect_caller_provenance("pop_var_caller", manifest=manifest)
                manifest["params"]["parameters"] = "fit"
                with self.assertRaises(InputValidationError) as raised:
                    collect_caller_provenance("pop_var_caller", manifest=manifest)

        self.assertEqual(raised.exception.code, "POP_VAR_CALLER_CLI_OUTDATED")
        self.assertEqual(raised.exception.context["missing"], ["estimate-parameters"])


if __name__ == "__main__":
    unittest.main()
