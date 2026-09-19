from pathlib import Path

from snp_pipeline.config_loader import load_config


PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_MANIFEST = PROJECT_ROOT / "config" / "manifests" / "manifest.example.yaml"


def test_example_manifest_has_required_sections() -> None:
    manifest = load_config(EXAMPLE_MANIFEST)

    assert set(manifest) == {
        "run",
        "inputs",
        "input_checksums",
        "resources",
        "runtime",
        "params",
        "caller_args",
    }
    assert manifest["run"]["caller"] == "freebayes"
    assert manifest["inputs"]["reference_fasta"]
    assert manifest["inputs"]["reads_bam"]
    assert manifest["inputs"]["reference_build"] == "GRCh38"
    assert manifest["input_checksums"]["reads_bam"]["algorithm"] == "md5"
    assert manifest["runtime"]["telemetry_sampling_interval_seconds"] == 1
    assert manifest["runtime"]["calculate_output_checksums"] is False
    assert manifest["runtime"]["existing_output_policy"] == "reuse"
