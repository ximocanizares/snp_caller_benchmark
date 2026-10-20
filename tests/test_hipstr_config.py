from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline import hipstr_config
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import RegionSource

DIGEST = "sha256:" + "ab" * 32
BINARY_SHA256 = "9" * 64
CATALOG_SHA256 = "c" * 64


def config_mapping() -> dict:
    return {
        "schema_version": hipstr_config.CONFIG_SCHEMA_VERSION,
        "study": {"id": "fixture_study", "description": "fixture"},
        "results_layout": "coverage_benchmark.yaml",
        "dataset": "giab_trio",
        "samples": ["HG002", "HG003"],
        "loci_regions": {"sample_field": "confident_bed"},
        "full_coverage": {"coverage": 300, "seed": 42, "alignment_field": "source_alignment"},
        "downsampled": {
            "coverages": [5, 10],
            "seeds": [42, 43],
            "alignment_template": "coverage_alignment",
        },
        "loci": {
            "directory": "hipstr_loci",
            "pop_var_caller": {
                "container_name": "snp-pipeline-dev",
                "container_workspace": "/workspace",
                "container_binary": "/opt/pvc/target/release/pvc",
                "binary_sha256": BINARY_SHA256,
            },
            "repeat_catalog_sha256": CATALOG_SHA256,
            "type_regions": {
                "min_period": 1,
                "max_period": 6,
                "max_str_len": 100,
                "max_str_bundle_len": 100,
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


def coverage_benchmark_mapping(**full_coverage) -> dict:
    return {
        "schema_version": "coverage-benchmark-config-v1",
        "dataset": "giab_trio",
        "samples": ["HG002", "HG003"],
        "callers": ["gatk"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": [5, 10], "seeds": [42, 43]},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
            **full_coverage,
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }


def write(tmp_path: Path, mapping: dict, *, layout: dict | None = None) -> Path:
    """The HipSTR config, beside the coverage benchmark config it names."""
    (tmp_path / "coverage_benchmark.yaml").write_text(
        yaml.safe_dump(layout or coverage_benchmark_mapping(), sort_keys=False),
        encoding="utf-8",
    )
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
    assert config.pop_var_caller.container_binary == "/opt/pvc/target/release/pvc"
    assert config.pop_var_caller.binary_sha256 == BINARY_SHA256
    assert config.loci_directory == Path("hipstr_loci")
    assert config.repeat_catalog_sha256 == CATALOG_SHA256
    assert config.loci_regions == RegionSource(sample_field="confident_bed")
    assert config.schema_version == "hipstr-ssr-genotyping-config-v5"
    assert not hasattr(config, "window_bp")


@pytest.mark.parametrize(
    ("mutate", "field"),
    [
        (lambda m: m.pop("dataset"), "dataset"),
        (lambda m: m["hipstr"]["image"].pop("digest"), "hipstr.image.digest"),
        (lambda m: m["loci"]["type_regions"].pop("flank_bp"), "loci.type_regions"),
        (lambda m: m["hipstr"]["params"].pop("min_reads"), "hipstr.params"),
        (lambda m: m["loci"].pop("repeat_catalog_sha256"), "loci.repeat_catalog_sha256"),
        (
            lambda m: m["loci"]["pop_var_caller"].pop("binary_sha256"),
            "loci.pop_var_caller.binary_sha256",
        ),
        (lambda m: m.pop("loci_regions"), "loci_regions"),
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
    """The layout files only its own full coverage under its run directory;
    any other number would land in a coverage_<label> directory nothing reads
    for full coverage."""
    mapping = config_mapping()
    mapping["full_coverage"]["coverage"] = 250

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "full_coverage.coverage" in str(raised.value)
    assert "300x" in str(raised.value)


def test_full_coverage_seed_must_be_the_one_the_results_layout_labels_it_with(
    tmp_path: Path,
) -> None:
    mapping = config_mapping()
    mapping["full_coverage"]["seed"] = 43

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "full_coverage.seed" in str(raised.value)


def test_another_full_coverage_is_accepted_when_the_layout_declares_it(
    tmp_path: Path,
) -> None:
    """No number is the toolkit's: 100x is full coverage if the study says so."""
    mapping = config_mapping()
    mapping["full_coverage"].update(coverage=100, seed=7)
    mapping["downsampled"]["coverages"] = [5, 10, 300]

    config = hipstr_config.load_hipstr_study_config(
        write(
            tmp_path,
            mapping,
            layout=coverage_benchmark_mapping(coverage=100, seed=7, run_directory="deep"),
        )
    )

    assert config.full_coverage.coverage == 100.0
    assert config.layout.full_coverage == 100.0
    assert config.layout.run_directory == "deep"
    assert 300.0 in config.downsampled.coverages


@pytest.mark.parametrize("value", [None, "", "missing.yaml"])
def test_the_results_layout_must_name_a_coverage_benchmark_config(
    tmp_path: Path, value: str | None
) -> None:
    mapping = config_mapping()
    if value is None:
        del mapping["results_layout"]
    else:
        mapping["results_layout"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "results_layout" in str(raised.value)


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
    [("loci", "directory"), ("outputs", "matrix_directory")],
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


# -- a study without a downsampled arm ------------------------------------------------------


def test_a_config_without_a_downsampled_block_has_no_downsampled_arm(tmp_path: Path) -> None:
    """A run of its own, called once at full coverage over one BED -- a cohort run
    -- has no downsampled cells, as its coverage benchmark run config has none."""
    mapping = config_mapping()
    del mapping["downsampled"]
    layout = coverage_benchmark_mapping()
    del layout["downsampled"]

    config = hipstr_config.load_hipstr_study_config(write(tmp_path, mapping, layout=layout))

    assert config.downsampled.coverages == ()
    assert config.downsampled.seeds == ()
    assert config.downsampled.alignment_template is None
    assert config.full_coverage.coverage == 300.0


@pytest.mark.parametrize(
    ("value", "field"),
    [
        (None, "downsampled"),
        ({"coverages": [5], "seeds": [42]}, "downsampled.alignment_template"),
        ({"coverages": [], "seeds": [], "alignment_template": "x"}, "downsampled.coverages"),
    ],
    ids=["left-empty", "half-declared", "empty-lists"],
)
def test_a_downsampled_block_that_is_there_must_be_complete(
    tmp_path: Path, value: object, field: str
) -> None:
    """Leaving the block out says there is no arm; an empty or partial one is a typo."""
    mapping = config_mapping()
    mapping["downsampled"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert raised.value.context["field"] == field


# -- v5: the loci come from pvc dev type-regions, which reads the repeat catalog ------------


def test_the_example_names_pvc_its_catalog_and_every_knob() -> None:
    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"

    config = hipstr_config.load_hipstr_study_config(example)

    assert config.schema_version == hipstr_config.CONFIG_SCHEMA_VERSION
    assert config.pop_var_caller.container_binary == "/opt/pop_var_caller/target/release/pvc"
    assert config.repeat_catalog_sha256 is not None
    assert len(config.repeat_catalog_sha256) == 64
    assert config.loci_regions == RegionSource(sample_field="confident_bed")
    assert config.describes_loci_build is True
    # The current pvc dev type-regions --help defaults (04077a95), every one stated.
    assert config.type_regions_thresholds == {
        "min_period": 1,
        "max_period": 6,
        "max_str_len": 100,
        "max_str_bundle_len": 100,
        "flank_bp": 15,
        "min_purity": 0.8,
        "min_score": 0,
        "min_copies": "8,6,6,6,5,4",
        "scan_match_reward": 2,
        "scan_mismatch_penalty": 7,
        "scan_min_copies": 2,
    }
    text = example.read_text()
    assert "window_bp" not in text
    assert "pop_var_caller_exp" not in text
    assert "typed_regions_reference_directory" not in text


@pytest.mark.parametrize("value", ["", "c" * 63, "g" * 64, 123, None])
def test_the_catalog_is_pinned_by_a_sha256(tmp_path: Path, value) -> None:
    """type-regions reads the catalog beside the reference it is given, and the
    catalog decides which repeats are found: another catalog is other loci."""
    mapping = config_mapping()
    mapping["loci"]["repeat_catalog_sha256"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "loci.repeat_catalog_sha256" in str(raised.value)


def test_the_pinned_catalog_sha256_is_read_lowercase(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["loci"]["repeat_catalog_sha256"] = "CD" * 32

    config = hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert config.repeat_catalog_sha256 == "cd" * 32


def test_the_window_of_v3_is_refused_in_v4(tmp_path: Path) -> None:
    """pvc dev type-regions has no --window-bp: a key nothing passes would look
    like it configures something."""
    mapping = config_mapping()
    mapping["loci"]["window_bp"] = 100000

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "window_bp" in str(raised.value)


def test_the_window_is_not_one_of_the_thresholds(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["loci"]["type_regions"]["window_bp"] = 100000

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "loci.type_regions" in str(raised.value)


def test_the_loci_regions_may_name_one_interval_of_the_machine(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["loci_regions"] = {"interval": "ssr_draw_union"}

    config = hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert config.loci_regions == RegionSource(interval="ssr_draw_union")


@pytest.mark.parametrize(
    "value",
    [
        "confident_bed",
        {},
        {"sample_field": "confident_bed", "interval": "x"},
        {"field": "confident_bed"},
        {"sample_field": ""},
        {"interval": 3},
    ],
)
def test_the_loci_regions_name_exactly_one_source(tmp_path: Path, value) -> None:
    mapping = config_mapping()
    mapping["loci_regions"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "loci_regions" in str(raised.value)


def test_the_catalog_link_directory_of_v2_is_refused_in_v4(tmp_path: Path) -> None:
    """A key v4 does not read would look like it configures something."""
    mapping = config_mapping()
    mapping["loci"]["typed_regions_reference_directory"] = "repeat_catalogs/typed_regions"

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "typed_regions_reference_directory" in str(raised.value)


def test_regions_field_is_a_v2_key(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["regions_field"] = "confident_bed"

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "regions_field" in str(raised.value)


def v4_mapping() -> dict:
    """A config pvc type-regions' loci were built under before 04077a95: v5's
    keys, and every threshold but the bundle cap, which it did not take."""
    mapping = config_mapping()
    mapping["schema_version"] = "hipstr-ssr-genotyping-config-v4"
    del mapping["loci"]["type_regions"]["max_str_bundle_len"]
    return mapping


def test_a_v4_config_still_loads_for_the_hipstr_runs_over_its_loci(tmp_path: Path) -> None:
    config = hipstr_config.load_hipstr_study_config(write(tmp_path, v4_mapping()))

    assert config.schema_version == "hipstr-ssr-genotyping-config-v4"
    assert config.repeat_catalog_sha256 == CATALOG_SHA256
    assert "max_str_bundle_len" not in config.type_regions_thresholds
    assert config.describes_loci_build is False


def test_a_v4_config_states_v4_s_thresholds_and_a_v5_config_v5_s(tmp_path: Path) -> None:
    """The bundle cap is a v5 threshold: a v4 config naming it, or a v5 config
    without it, is refused naming the thresholds of its version."""
    for mapping, version in (
        (v4_mapping(), "hipstr-ssr-genotyping-config-v4"),
        (config_mapping(), "hipstr-ssr-genotyping-config-v5"),
    ):
        type_regions = mapping["loci"]["type_regions"]
        if "max_str_bundle_len" in type_regions:
            del type_regions["max_str_bundle_len"]
        else:
            type_regions["max_str_bundle_len"] = 100
        with pytest.raises(InputValidationError) as raised:
            hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))
        assert raised.value.code == "HIPSTR_CONFIG_INVALID"
        assert f"type-regions thresholds of {version}" in str(raised.value)


def v3_mapping() -> dict:
    """A config the retired experimental binary's loci were built under."""
    mapping = config_mapping()
    mapping["schema_version"] = "hipstr-ssr-genotyping-config-v3"
    del mapping["loci"]["type_regions"]["max_str_bundle_len"]
    del mapping["loci"]["repeat_catalog_sha256"]
    mapping["loci"]["window_bp"] = 100000
    mapping["loci"]["pop_var_caller"]["container_binary"] = "/opt/pvc/target/release/exp_binary"
    return mapping


def test_a_v3_config_still_loads_for_the_hipstr_runs_over_its_loci(tmp_path: Path) -> None:
    config = hipstr_config.load_hipstr_study_config(write(tmp_path, v3_mapping()))

    assert config.schema_version == "hipstr-ssr-genotyping-config-v3"
    assert config.loci_regions == RegionSource(sample_field="confident_bed")
    assert config.pop_var_caller.binary_sha256 == BINARY_SHA256
    assert config.repeat_catalog_sha256 is None
    assert config.describes_loci_build is False


@pytest.mark.parametrize("value", [0, -1, 2.5, "100000", True, None])
def test_a_v3_config_is_read_as_v3_was(tmp_path: Path, value) -> None:
    """Its window is still checked as v3 checked it, though nothing passes it."""
    mapping = v3_mapping()
    mapping["loci"]["window_bp"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert "loci.window_bp" in str(raised.value)

    mapping = v3_mapping()
    mapping["loci"]["repeat_catalog_sha256"] = CATALOG_SHA256
    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))
    assert "repeat_catalog_sha256" in str(raised.value)


def v2_mapping() -> dict:
    mapping = v3_mapping()
    mapping["schema_version"] = "hipstr-ssr-genotyping-config-v2"
    del mapping["loci_regions"]
    mapping["regions_field"] = "confident_bed"
    del mapping["loci"]["window_bp"]
    mapping["loci"]["typed_regions_reference_directory"] = "repeat_catalogs/typed_regions"
    mapping["loci"]["pop_var_caller"]["container_binary"] = (
        "/opt/pvc/target/release/pop_var_caller"
    )
    del mapping["loci"]["pop_var_caller"]["binary_sha256"]
    return mapping


def test_a_v2_config_still_loads_with_its_regions_field_as_the_loci_regions(
    tmp_path: Path,
) -> None:
    """HipSTR runs over loci built under a v2 config keep reading it; only the
    loci build needs v5."""
    config = hipstr_config.load_hipstr_study_config(write(tmp_path, v2_mapping()))

    assert config.schema_version == "hipstr-ssr-genotyping-config-v2"
    assert config.loci_regions == RegionSource(sample_field="confident_bed")
    assert config.pop_var_caller.binary_sha256 is None
    assert config.repeat_catalog_sha256 is None
    assert config.type_regions_thresholds["flank_bp"] == 15


def test_a_v2_config_is_read_as_v2_was(tmp_path: Path) -> None:
    mapping = v2_mapping()
    del mapping["loci"]["typed_regions_reference_directory"]

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "loci.typed_regions_reference_directory" in str(raised.value)

    mapping = v2_mapping()
    mapping["loci_regions"] = {"sample_field": "confident_bed"}
    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))
    assert "loci_regions" in str(raised.value)


@pytest.mark.parametrize("value", ["", "9" * 63, "G" * 64, 123])
def test_the_binary_is_pinned_by_a_sha256(tmp_path: Path, value) -> None:
    mapping = config_mapping()
    mapping["loci"]["pop_var_caller"]["binary_sha256"] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert "loci.pop_var_caller.binary_sha256" in str(raised.value)


def test_the_pinned_binary_sha256_is_read_lowercase(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["loci"]["pop_var_caller"]["binary_sha256"] = "AB" * 32

    config = hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert config.pop_var_caller.binary_sha256 == "ab" * 32


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("min_period", 1.0),
        ("max_period", "6"),
        ("max_str_len", True),
        ("flank_bp", 15.5),
        ("min_score", None),
        ("scan_match_reward", "2"),
        ("scan_mismatch_penalty", 7.0),
        ("scan_min_copies", False),
        ("min_purity", 1.5),
        ("min_purity", -0.1),
        ("min_purity", "0.8"),
        ("min_purity", True),
        ("min_copies", "8, 6,6,6,5,4"),
        ("min_copies", "8,6,6,6,5"),
        ("min_copies", [8, 6, 6, 6, 5, 4]),
    ],
)
def test_every_threshold_is_typed_when_the_config_is_read(tmp_path: Path, key, value) -> None:
    """A threshold of the wrong type would be refused only after a whole run,
    by the header comparison; it is refused here instead."""
    mapping = config_mapping()
    mapping["loci"]["type_regions"][key] = value

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "HIPSTR_CONFIG_INVALID"
    assert key in str(raised.value)


def test_a_purity_written_as_an_integer_is_a_purity(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["loci"]["type_regions"]["min_purity"] = 1

    config = hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert config.type_regions_thresholds["min_purity"] == 1.0


def test_only_a_v5_config_describes_the_loci_build(tmp_path: Path) -> None:
    v5 = hipstr_config.load_hipstr_study_config(write(tmp_path, config_mapping()))
    v4 = hipstr_config.load_hipstr_study_config(write(tmp_path, v4_mapping()))
    v3 = hipstr_config.load_hipstr_study_config(write(tmp_path, v3_mapping()))
    v2 = hipstr_config.load_hipstr_study_config(write(tmp_path, v2_mapping()))

    assert v5.describes_loci_build is True
    assert v4.describes_loci_build is False
    assert v3.describes_loci_build is False
    assert v2.describes_loci_build is False


@pytest.mark.parametrize("flank_bp", [10, 30])
def test_a_flank_other_than_the_catalog_s_is_refused_naming_why(tmp_path: Path, flank_bp) -> None:
    mapping = config_mapping()
    mapping["loci"]["type_regions"]["flank_bp"] = flank_bp

    with pytest.raises(InputValidationError) as raised:
        hipstr_config.load_hipstr_study_config(write(tmp_path, mapping))

    assert raised.value.code == "TYPE_REGIONS_FLANK_FIXED"
    assert raised.value.context["field"] == "loci.type_regions.flank_bp"
