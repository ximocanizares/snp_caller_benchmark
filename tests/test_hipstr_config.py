from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline import hipstr_config
from snp_pipeline.errors import InputValidationError

DIGEST = "sha256:" + "ab" * 32


def config_mapping() -> dict:
    return {
        "schema_version": hipstr_config.CONFIG_SCHEMA_VERSION,
        "study": {"id": "fixture_study", "description": "fixture"},
        "dataset": "giab_trio",
        "samples": ["HG002", "HG003"],
        "regions_field": "confident_bed",
        "full_coverage": {"coverage": 300, "seed": 42, "alignment_field": "source_alignment"},
        "downsampled": {
            "coverages": [5, 10],
            "seeds": [42, 43],
            "alignment_template": "coverage_alignment",
        },
        "loci": {
            "directory": "hipstr_loci",
            "typed_regions_reference_directory": "repeat_catalogs/typed_regions",
            "pop_var_caller": {
                "container_name": "snp-pipeline-dev",
                "container_workspace": "/workspace",
                "container_binary": "/opt/pvc/target/release/pop_var_caller",
            },
            "type_regions": {
                "min_period": 1,
                "max_period": 6,
                "max_str_len": 100,
                "flank_bp": 15,
                "min_purity": 0.8,
                "min_score": 0,
                "min_copies": "8,6,6,6,5,4",
                "scan_match_reward": 2,
                "scan_mismatch_penalty": 7,
                "scan_min_copies": 2,
            },
        },
        "hipstr": {
            "image": {
                "repository": "quay.io/biocontainers/hipstr",
                "tag": "0.7--hcf09f9e_1",
                "digest": DIGEST,
                "expected_version": "v0.7",
            },
            "params": {
                "def_stutter_model": True,
                "min_reads": 1,
                "max_reads": 1000000,
                "max_str_len": 100,
                "max_flank_indel": 0.15,
                "max_haps": 1000,
                "max_hap_flanks": 4,
                "min_flank_freq": 0.01,
                "max_mate_dist": 1000,
                "no_rmdup": False,
                "use_unpaired": False,
                "output_filters": True,
                "haploid_chrs": [],
            },
            "resources": {"cpus": 1, "memory_gb": 4},
            "runtime": {"telemetry_sampling_interval_seconds": 1},
        },
        "outputs": {"matrix_directory": "hipstr_ssr_genotyping"},
    }


def write(tmp_path: Path, mapping: dict) -> Path:
    path = tmp_path / "hipstr.run.yaml"
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def test_a_complete_config_loads_with_every_value_as_written(tmp_path: Path) -> None:
    config = hipstr_config.load_hipstr_study_config(write(tmp_path, config_mapping()))

    assert config.samples == ("HG002", "HG003")
    assert config.full_coverage.coverage == 300.0
    assert config.full_coverage.seed == 42
    assert config.downsampled.coverages == (5.0, 10.0)
    assert config.downsampled.seeds == (42, 43)
    assert config.image.pinned_reference == f"quay.io/biocontainers/hipstr@{DIGEST}"
    assert config.image.tagged_reference == "quay.io/biocontainers/hipstr:0.7--hcf09f9e_1"
    assert config.hipstr_params["min_reads"] == 1
    assert config.type_regions_thresholds["flank_bp"] == 15
    assert config.pop_var_caller.container_binary == "/opt/pvc/target/release/pop_var_caller"
    assert config.loci_directory == Path("hipstr_loci")


@pytest.mark.parametrize(
    ("mutate", "field"),
    [
        (lambda m: m.pop("dataset"), "dataset"),
        (lambda m: m["hipstr"]["image"].pop("digest"), "hipstr.image.digest"),
        (lambda m: m["loci"]["type_regions"].pop("flank_bp"), "loci.type_regions"),
        (lambda m: m["hipstr"]["params"].pop("min_reads"), "hipstr.params"),
    ],
)
def test_a_missing_value_is_an_error_naming_it_not_a_default(
    tmp_path: Path, mutate, field: str
) -> None:
    mapping = config_mapping()
    mutate(mapping)

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert field in str(raised.value)


def test_an_unknown_top_level_key_is_refused_as_a_likely_typo(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["sampels"] = ["HG004"]

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "sampels" in str(raised.value)


def test_the_image_must_be_pinned_by_a_sha256_digest(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["hipstr"]["image"]["digest"] = "latest"

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"


def test_full_coverage_must_be_the_coverage_the_results_layout_calls_full(
    tmp_path: Path,
) -> None:
    """run_paths puts the full-coverage arm under <sample>_selected_100/ only
    for FULL_COVERAGE; any other number would land in a coverage_<label>
    directory nothing reads for full coverage."""
    mapping = config_mapping()
    mapping["full_coverage"]["coverage"] = 250

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "full_coverage.coverage" in str(raised.value)


def test_hipstr_and_type_regions_must_share_the_microsatellite_ceiling(
    tmp_path: Path,
) -> None:
    mapping = config_mapping()
    mapping["hipstr"]["params"]["max_str_len"] = 150

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "max_str_len" in str(raised.value)


def test_an_unknown_hipstr_parameter_is_refused(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["hipstr"]["params"]["stutter_magic"] = True

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "stutter_magic" in str(raised.value)


def test_the_example_config_shipped_with_the_toolkit_loads() -> None:
    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"

    config = hipstr_config.load_hipstr_study_config(example)

    assert config.image.digest.startswith("sha256:")


@pytest.mark.parametrize(
    ("section", "key"),
    [("loci", "directory"), ("loci", "typed_regions_reference_directory"),
     ("outputs", "matrix_directory")],
)
@pytest.mark.parametrize("value", ["../elsewhere", "/abs/path", "a/../../b"])
def test_a_directory_that_climbs_out_of_its_root_is_refused(
    tmp_path: Path, section: str, key: str, value: str
) -> None:
    mapping = config_mapping()
    mapping[section][key] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert f"{section}.{key}" in str(raised.value)


@pytest.mark.parametrize(
    ("field", "value"),
    [("samples", ["HG002", "HG002"]), ("downsampled.seeds", [42, 42]),
     ("downsampled.coverages", [5, 5.0])],
)
def test_a_value_listed_twice_is_refused(tmp_path: Path, field: str, value: list) -> None:
    mapping = config_mapping()
    section, _, key = field.rpartition(".")
    (mapping[section] if section else mapping)[key] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"


def test_a_read_floor_below_one_is_refused(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["hipstr"]["params"]["min_reads"] = 0

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "min_reads" in str(raised.value)
