"""A stratification set: which strata of a machine's stratification source a
study's hap.py runs get, per sample, pinned by checksum.

The source is a hap.py-format index (``<id><TAB><path relative to the index>``)
the machine configuration declares under ``stratification_sources``. The set,
tracked in the study, selects strata from it by directory, exact id or id glob,
common to every sample or for one sample only, and names a pins file that
records each selected file's size and sha256. Everything here is synthetic:
contigs ctgA and ctgB, samples sampleA and sampleB, and directories named for
nothing in particular.
"""

from __future__ import annotations

import hashlib
import os
import shutil
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark import stratification_set as strata
from snp_pipeline.benchmark.happy import (
    HappyStratificationFile,
    happy_stratification_file,
    happy_stratification_matches,
    happy_stratification_record,
    write_happy_stratification_record,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import load_machine_config

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / "stratification_set.example.yaml"

# The synthetic release: index order is the order every selection keeps.
INDEX_ROWS = (
    ("rep_homopolymer", "Repeats/rep_homopolymer.bed"),
    ("rep_tandem", "Repeats/rep_tandem.bed.gz"),
    ("repx_extra", "RepeatsExtra/repx_extra.bed"),
    ("map_low", "Mappability/map_low.bed"),
    ("map_high", "Mappability/map_high.bed"),
    ("sampleA_cnv", "PerSample/sampleA_cnv.bed"),
    ("sampleA_sv", "PerSample/sampleA_sv.bed"),
    ("sampleB_cnv", "PerSample/sampleB_cnv.bed"),
    ("sampleC_cnv", "PerSample/sampleC_cnv.bed"),
)


def write_release(root: Path, rows=INDEX_ROWS) -> Path:
    """An index and one small BED per stratum, under ``root``."""
    root.mkdir(parents=True, exist_ok=True)
    for number, (stratum_id, relative) in enumerate(rows):
        bed = root / relative
        bed.parent.mkdir(parents=True, exist_ok=True)
        bed.write_text(f"ctgA\t{number * 10}\t{number * 10 + 5}\n", encoding="utf-8")
        assert stratum_id
    index = root / "index.tsv"
    index.write_text("".join(f"{i}\t{p}\n" for i, p in rows), encoding="utf-8")
    return index


def write_machine(
    tmp_path: Path,
    *,
    index: str = "${source}/release/index.tsv",
    name: str = "machine.yaml",
    extra: str = "",
) -> Path:
    config = tmp_path / name
    config.write_text(
        "machine:\n  id: fixture\n"
        f"roots:\n  source: {tmp_path / 'src'}\n  data: {tmp_path / 'data'}\n"
        f"  results: {tmp_path / 'out'}\n"
        "stratification_sources:\n"
        f"  fixture_release:\n    index: \"{index}\"\n{extra}",
        encoding="utf-8",
    )
    return config


def set_mapping(**overrides) -> dict:
    mapping = {
        "schema_version": "stratification-set-v1",
        "name": "fixture_set",
        "source": "fixture_release",
        "common": [{"directory": "Repeats"}, {"id": "map_low"}],
        "samples": {
            "sampleA": [{"directory": "PerSample", "id_glob": "sampleA_*"}],
            "sampleB": [{"directory": "PerSample", "id_glob": "sampleB_*"}],
        },
        "pins": "fixture_set.pins.tsv",
    }
    mapping.update(overrides)
    return mapping


def write_set(tmp_path: Path, file_name: str = "fixture_set.yaml", **overrides) -> Path:
    directory = tmp_path / "study" / "config"
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / file_name
    path.write_text(yaml.safe_dump(set_mapping(**overrides), sort_keys=False), encoding="utf-8")
    return path


@pytest.fixture()
def release(tmp_path: Path) -> Path:
    return write_release(tmp_path / "src" / "release")


@pytest.fixture()
def machine(tmp_path: Path, release: Path):
    return load_machine_config(write_machine(tmp_path))


def resolved(tmp_path: Path, machine, **overrides):
    definition = strata.load_stratification_set(write_set(tmp_path, **overrides))
    index = strata.load_stratification_index(
        machine.stratification_source(definition.source).index
    )
    return strata.resolve_selection(definition, index)


def code_of(raised: pytest.ExceptionInfo) -> str:
    return raised.value.code


# -- the index -------------------------------------------------------------------


def test_an_index_lists_its_strata_in_file_order(release: Path) -> None:
    index = strata.load_stratification_index(release)

    assert [entry.stratum_id for entry in index.entries] == [row[0] for row in INDEX_ROWS]
    assert index.entries[1].path == "Repeats/rep_tandem.bed.gz"
    assert index.file(index.entries[1]) == release.parent / "Repeats" / "rep_tandem.bed.gz"


def test_an_index_path_is_normalized_when_it_stays_inside_the_index_directory(
    tmp_path: Path,
) -> None:
    index = tmp_path / "index.tsv"
    index.write_text("a\tgroupB/../groupA/a.bed\n", encoding="utf-8")

    assert strata.load_stratification_index(index).entries[0].path == "groupA/a.bed"


@pytest.mark.parametrize(
    ("text", "code"),
    [
        ("", "STRATIFICATION_INDEX_INVALID"),
        ("only_an_id\n", "STRATIFICATION_INDEX_INVALID"),
        ("a\tA/a.bed\textra\n", "STRATIFICATION_INDEX_INVALID"),
        ("a\t\n", "STRATIFICATION_INDEX_INVALID"),
        (" a\tA/a.bed\n", "STRATIFICATION_INDEX_INVALID"),
        ("a\t/abs/a.bed\n", "STRATIFICATION_INDEX_INVALID"),
        ("a\t../outside/a.bed\n", "STRATIFICATION_INDEX_INVALID"),
        ("a\tA/a.bed\na\tB/a.bed\n", "STRATIFICATION_INDEX_DUPLICATE_ID"),
    ],
)
def test_an_index_hap_py_would_misread_is_refused(tmp_path: Path, text: str, code: str) -> None:
    index = tmp_path / "index.tsv"
    index.write_text(text, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_index(index)

    assert code_of(raised) == code
    assert str(index) in str(raised.value)


def test_blank_lines_of_an_index_are_skipped_as_hap_py_skips_them(tmp_path: Path) -> None:
    index = tmp_path / "index.tsv"
    index.write_text("a\tA/a.bed\n\nb\tB/b.bed\n", encoding="utf-8")

    assert [e.stratum_id for e in strata.load_stratification_index(index).entries] == ["a", "b"]


def test_an_absent_index_is_named(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_index(tmp_path / "absent.tsv")

    assert code_of(raised) == "STRATIFICATION_INDEX_UNREADABLE"


def test_checking_an_index_names_every_file_it_lists_that_is_absent(release: Path) -> None:
    (release.parent / "Mappability" / "map_high.bed").unlink()
    (release.parent / "PerSample" / "sampleC_cnv.bed").unlink()

    with pytest.raises(InputValidationError) as raised:
        strata.check_stratification_index(release)

    assert code_of(raised) == "STRATIFICATION_INDEX_FILE_MISSING"
    assert "map_high" in str(raised.value) and "sampleC_cnv" in str(raised.value)


# -- the set and its selectors ---------------------------------------------------------


def test_a_set_selects_common_strata_and_each_sample_s_own_in_index_order(
    tmp_path: Path, machine
) -> None:
    selection = resolved(tmp_path, machine)

    assert selection.common_ids == ("rep_homopolymer", "rep_tandem", "map_low")
    assert selection.stratum_ids("sampleA") == (
        "rep_homopolymer",
        "rep_tandem",
        "map_low",
        "sampleA_cnv",
        "sampleA_sv",
    )
    assert selection.stratum_ids("sampleB") == (
        "rep_homopolymer",
        "rep_tandem",
        "map_low",
        "sampleB_cnv",
    )
    # Another sample's strata never reach a sample.
    assert "sampleB_cnv" not in selection.stratum_ids("sampleA")


def test_a_directory_selector_matches_whole_path_components(tmp_path: Path, machine) -> None:
    """``Repeats`` is not a prefix of ``RepeatsExtra/``."""
    selection = resolved(tmp_path, machine, common=[{"directory": "Repeats/"}])

    assert selection.common_ids == ("rep_homopolymer", "rep_tandem")


@pytest.mark.parametrize(
    ("selector", "expected"),
    [
        ({"id": "map_high"}, ("map_high",)),
        ({"id_glob": "map_*"}, ("map_low", "map_high")),
        ({"id_glob": "*_cnv"}, ("sampleA_cnv", "sampleB_cnv", "sampleC_cnv")),
        ({"directory": "Mappability", "id_glob": "*_low"}, ("map_low",)),
        ({"directory": "PerSample", "id_glob": "sampleA_*"}, ("sampleA_cnv", "sampleA_sv")),
    ],
)
def test_each_selector_shape_selects_what_it_says(
    tmp_path: Path, machine, selector: dict, expected: tuple
) -> None:
    selection = resolved(
        tmp_path, machine, common=[selector], samples={"sampleA": [], "sampleB": []}
    )

    assert selection.common_ids == expected
    assert selection.stratum_ids("sampleA") == expected


def test_a_sample_may_have_only_the_common_strata(tmp_path: Path, machine) -> None:
    selection = resolved(
        tmp_path, machine, samples={"sampleA": [], "sampleB": [{"id": "sampleB_cnv"}]}
    )

    assert selection.stratum_ids("sampleA") == selection.common_ids


@pytest.mark.parametrize(
    "selector",
    [
        {"directory": "Nowhere"},
        {"id": "absent"},
        {"id_glob": "zzz_*"},
        {"directory": "Repeats", "id_glob": "map_*"},
    ],
)
def test_a_selector_that_matches_nothing_is_refused_naming_it(
    tmp_path: Path, machine, selector: dict
) -> None:
    with pytest.raises(InputValidationError) as raised:
        resolved(tmp_path, machine, common=[{"directory": "Repeats"}, selector])

    assert code_of(raised) == "STRATIFICATION_SELECTOR_MATCHES_NOTHING"
    assert "common[1]" in str(raised.value)


def test_a_sample_selector_that_matches_nothing_names_its_sample(
    tmp_path: Path, machine
) -> None:
    with pytest.raises(InputValidationError) as raised:
        resolved(
            tmp_path,
            machine,
            samples={"sampleA": [{"id": "sampleA_cnv"}], "sampleB": [{"id_glob": "nope*"}]},
        )

    assert code_of(raised) == "STRATIFICATION_SELECTOR_MATCHES_NOTHING"
    assert "samples.sampleB[0]" in str(raised.value)


@pytest.mark.parametrize(
    ("common", "samples"),
    [
        # Two common selectors choose the same stratum.
        ([{"directory": "Repeats"}, {"id": "rep_tandem"}], {"sampleA": [], "sampleB": []}),
        # A sample's selector chooses a common stratum.
        ([{"directory": "Repeats"}], {"sampleA": [{"id_glob": "rep_*"}], "sampleB": []}),
        # Two of a sample's selectors overlap.
        (
            [{"id": "map_low"}],
            {"sampleA": [{"id": "sampleA_cnv"}, {"id_glob": "sampleA_*"}], "sampleB": []},
        ),
    ],
)
def test_a_stratum_chosen_twice_is_refused_naming_both_selectors(
    tmp_path: Path, machine, common, samples
) -> None:
    with pytest.raises(InputValidationError) as raised:
        resolved(tmp_path, machine, common=common, samples=samples)

    assert code_of(raised) == "STRATIFICATION_SELECTION_DUPLICATE"


@pytest.mark.parametrize("reserved", ["*", "CONF", "TS_contained", "TS_boundary"])
def test_a_stratum_whose_id_hap_py_uses_itself_is_refused(
    tmp_path: Path, reserved: str
) -> None:
    index = write_release(
        tmp_path / "src" / "release", rows=(*INDEX_ROWS, (reserved, "Other/x.bed"))
    )
    machine = load_machine_config(write_machine(tmp_path))
    assert machine.stratification_source("fixture_release").index == index

    with pytest.raises(InputValidationError) as raised:
        resolved(tmp_path, machine, common=[{"directory": "Other"}])

    assert code_of(raised) == "STRATIFICATION_ID_RESERVED"


@pytest.mark.parametrize(
    ("overrides", "field"),
    [
        ({"schema_version": "stratification-set-v0"}, "schema_version"),
        ({"name": ""}, "name"),
        ({"name": "has space"}, "name"),
        ({"name": "../escape"}, "name"),
        ({"source": None}, "source"),
        ({"common": {"directory": "Repeats"}}, "common"),
        ({"samples": []}, "samples"),
        ({"samples": {}}, "samples"),
        ({"samples": {"sampleA": None}}, "samples.sampleA"),
        ({"samples": {"bad,id": []}}, "samples"),
        ({"pins": None}, "pins"),
        ({"pins": "/abs/pins.tsv"}, "pins"),
        ({"unknown": 1}, "unknown"),
    ],
)
def test_a_malformed_set_is_refused_naming_the_field(
    tmp_path: Path, overrides: dict, field: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_set(tmp_path, **overrides))

    assert code_of(raised) == "STRATIFICATION_SET_INVALID"
    assert field in str(raised.value)


@pytest.mark.parametrize(
    "selector",
    [
        {},
        {"directory": ""},
        {"id": "a", "id_glob": "a*"},
        {"id": "a", "directory": "Repeats"},
        {"directory": "/abs"},
        {"directory": "../up"},
        {"regex": "a.*"},
        # A label selects nothing on its own, and is a non-empty string.
        {"group": "repeats"},
        {"directory": "Repeats", "group": ""},
        {"directory": "Repeats", "group": 3},
        "Repeats",
    ],
)
def test_a_selector_of_another_shape_is_refused(tmp_path: Path, selector) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_set(tmp_path, common=[selector]))

    assert code_of(raised) == "STRATIFICATION_SELECTOR_INVALID"
    assert "common[0]" in str(raised.value)


def test_a_set_that_is_not_there_is_named(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(tmp_path / "absent.yaml")

    assert code_of(raised) == "STRATIFICATION_SET_MISSING"


def test_a_source_the_machine_does_not_declare_is_named(tmp_path: Path, machine) -> None:
    set_path = write_set(tmp_path, source="other_release")

    with pytest.raises(InputValidationError) as raised:
        strata.pin_stratification_set(set_path, machine)

    assert code_of(raised) == "MACHINE_CONFIG_STRATIFICATION_SOURCE_UNKNOWN"
    assert "fixture_release" in str(raised.value)


def test_the_example_shipped_with_the_toolkit_selects_what_it_says(tmp_path: Path) -> None:
    """Against an index shaped as its comments describe the release: a typo in
    one of its selectors would select nothing, and be refused."""
    index = write_release(
        tmp_path / "example_release",
        rows=(
            ("homopolymer_ge7", "Repeats/homopolymer_ge7.bed.gz"),
            ("tandem_repeats", "Repeats/tandem_repeats.bed.gz"),
            ("low_mappability", "Mappability/low_mappability.bed.gz"),
            ("segmental_duplications", "Duplications/segmental_duplications.bed.gz"),
            ("sampleA_cnv", "PerSample/sampleA_cnv.bed.gz"),
            ("sampleB_cnv", "PerSample/sampleB_cnv.bed.gz"),
            ("sampleB_sv", "PerSample/sampleB_sv.bed.gz"),
            ("sampleD_cnv", "PerSample/sampleD_cnv.bed.gz"),
        ),
    )
    definition = strata.load_stratification_set(EXAMPLE)

    selection = strata.resolve_selection(definition, strata.load_stratification_index(index))

    assert definition.pins.parent == EXAMPLE.parent
    assert selection.common_ids == (
        "homopolymer_ge7",
        "tandem_repeats",
        "low_mappability",
        "segmental_duplications",
    )
    assert selection.stratum_ids("sampleA")[4:] == ("sampleA_cnv",)
    assert selection.stratum_ids("sampleB")[4:] == ("sampleB_cnv", "sampleB_sv")
    assert selection.stratum_ids("sampleC") == selection.common_ids


# -- pins ------------------------------------------------------------------------------


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_pinning_records_each_selected_file_and_the_index(
    tmp_path: Path, machine, release: Path
) -> None:
    set_path = write_set(tmp_path)

    pins = strata.pin_stratification_set(set_path, machine)

    pins_path = set_path.parent / "fixture_set.pins.tsv"
    text = pins_path.read_text(encoding="utf-8")
    assert pins.path == pins_path
    assert f"# index_sha256\t{_sha256(release)}\n" in text
    assert "# set\tfixture_set\n" in text and "# source\tfixture_release\n" in text
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
    assert rows[0] == ["stratum_id", "path", "bytes", "sha256", "samples"]
    by_id = {row[0]: row for row in rows[1:]}
    # Index order, every stratum any sample gets, and none other.
    assert [row[0] for row in rows[1:]] == [
        "rep_homopolymer",
        "rep_tandem",
        "map_low",
        "sampleA_cnv",
        "sampleA_sv",
        "sampleB_cnv",
    ]
    bed = release.parent / "Repeats" / "rep_tandem.bed.gz"
    assert by_id["rep_tandem"] == [
        "rep_tandem",
        "Repeats/rep_tandem.bed.gz",
        str(bed.stat().st_size),
        _sha256(bed),
        "sampleA,sampleB",
    ]
    assert by_id["sampleA_sv"][4] == "sampleA"


def test_a_verified_set_gives_each_sample_its_strata(tmp_path: Path, machine, release) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)

    verified = strata.load_verified_stratification_set(
        set_path, machine, samples=("sampleA", "sampleB")
    )

    assert verified.name == "fixture_set"
    assert verified.source == "fixture_release"
    assert verified.pins_sha256 == _sha256(set_path.parent / "fixture_set.pins.tsv")
    assert [s.stratum_id for s in verified.strata("sampleB")] == [
        "rep_homopolymer",
        "rep_tandem",
        "map_low",
        "sampleB_cnv",
    ]
    assert verified.strata("sampleB")[3].file == release.parent / "PerSample" / "sampleB_cnv.bed"


def test_pinning_again_without_a_change_rewrites_nothing(tmp_path: Path, machine) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    pins_path = set_path.parent / "fixture_set.pins.tsv"
    before = pins_path.stat().st_mtime_ns

    strata.pin_stratification_set(set_path, machine)

    assert pins_path.stat().st_mtime_ns == before


def test_a_differing_pins_file_is_replaced_only_with_force(
    tmp_path: Path, machine, release: Path
) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    pins_path = set_path.parent / "fixture_set.pins.tsv"
    (release.parent / "Repeats" / "rep_homopolymer.bed").write_text("ctgB\t0\t9\n")

    with pytest.raises(InputValidationError) as raised:
        strata.pin_stratification_set(set_path, machine)

    assert code_of(raised) == "STRATIFICATION_PINS_EXIST"
    assert "--force" in str(raised.value)
    old = pins_path.read_text(encoding="utf-8")

    strata.pin_stratification_set(set_path, machine, force=True)

    assert pins_path.read_text(encoding="utf-8") != old
    strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))


def test_a_run_without_pins_is_refused_saying_how_to_pin(tmp_path: Path, machine) -> None:
    set_path = write_set(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_PINS_MISSING"
    assert "snp_pipeline.benchmark.stratification_set pin" in str(raised.value)


@pytest.mark.parametrize(
    "change",
    ["content", "same_size_content", "index"],
)
def test_a_file_that_no_longer_matches_its_pin_is_refused(
    tmp_path: Path, machine, release: Path, change: str
) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    bed = release.parent / "Mappability" / "map_low.bed"
    if change == "content":
        bed.write_text("ctgA\t0\t1000\nctgB\t0\t5\n", encoding="utf-8")
    elif change == "same_size_content":
        text = bed.read_text(encoding="utf-8")
        bed.write_text(text.replace("ctgA", "ctgB"), encoding="utf-8")
    else:
        release.write_text(release.read_text(encoding="utf-8") + "\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_PIN_MISMATCH"
    message = str(raised.value)
    assert ("map_low" in message) if change != "index" else ("index" in message)
    assert "pin" in message and "different experiment" in message


@pytest.mark.parametrize(
    "overrides",
    [
        {"common": [{"directory": "Repeats"}]},
        {"common": [{"directory": "Repeats"}, {"id": "map_low"}, {"id": "map_high"}]},
        {
            "samples": {
                "sampleA": [{"id": "sampleA_cnv"}],
                "sampleB": [{"directory": "PerSample", "id_glob": "sampleB_*"}],
            }
        },
        {
            "samples": {
                "sampleA": [{"directory": "PerSample", "id_glob": "sampleA_*"}],
                "sampleB": [{"id": "sampleA_sv"}, {"id": "sampleB_cnv"}],
            }
        },
        {"name": "renamed_set"},
    ],
)
def test_a_selection_that_changed_since_it_was_pinned_is_refused(
    tmp_path: Path, machine, overrides: dict
) -> None:
    strata.pin_stratification_set(write_set(tmp_path), machine)
    set_path = write_set(tmp_path, **overrides)

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_SELECTION_CHANGED"
    assert "pin" in str(raised.value)


def test_a_malformed_pins_file_is_refused(tmp_path: Path, machine) -> None:
    set_path = write_set(tmp_path)
    (set_path.parent / "fixture_set.pins.tsv").write_text("not pins\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_PINS_INVALID"


def test_a_run_sample_the_set_does_not_list_is_refused(tmp_path: Path, machine) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(
            set_path, machine, samples=("sampleA", "sampleC")
        )

    assert code_of(raised) == "STRATIFICATION_SET_SAMPLE_MISSING"
    assert "sampleC" in str(raised.value)


def test_a_run_sample_that_gets_no_stratum_is_refused(tmp_path: Path, machine) -> None:
    set_path = write_set(
        tmp_path,
        common=[],
        samples={"sampleA": [{"id": "sampleA_cnv"}], "sampleB": []},
    )
    strata.pin_stratification_set(set_path, machine)

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleB",))

    assert code_of(raised) == "STRATIFICATION_SET_SAMPLE_EMPTY"


# -- the command line -------------------------------------------------------------------


def test_the_pin_command_writes_the_pins_and_reports_the_counts(
    tmp_path: Path, machine, capsys
) -> None:
    set_path = write_set(tmp_path)

    code = strata.main(["pin", str(set_path), "--machine-config", str(machine.path)])

    out = capsys.readouterr().out
    assert code == 0
    assert (set_path.parent / "fixture_set.pins.tsv").is_file()
    assert "common: 3 strata" in out
    assert "sampleA: 5 strata" in out and "sampleB: 4 strata" in out


def test_the_verify_command_reports_a_mismatch_by_its_code(
    tmp_path: Path, machine, release: Path, capsys
) -> None:
    set_path = write_set(tmp_path)
    assert strata.main(["pin", str(set_path), "--machine-config", str(machine.path)]) == 0
    assert strata.main(["verify", str(set_path), "--machine-config", str(machine.path)]) == 0
    (release.parent / "Mappability" / "map_low.bed").write_text("ctgB\t0\t1\n")

    code = strata.main(["verify", str(set_path), "--machine-config", str(machine.path)])

    assert code != 0
    assert "ERROR [STRATIFICATION_PIN_MISMATCH]" in capsys.readouterr().err


def test_the_pin_command_refuses_a_differing_pins_file_without_force(
    tmp_path: Path, machine, release: Path, capsys
) -> None:
    set_path = write_set(tmp_path)
    assert strata.main(["pin", str(set_path), "--machine-config", str(machine.path)]) == 0
    (release.parent / "Mappability" / "map_low.bed").write_text("ctgB\t0\t1\n")

    assert strata.main(["pin", str(set_path), "--machine-config", str(machine.path)]) != 0
    assert "STRATIFICATION_PINS_EXIST" in capsys.readouterr().err
    assert (
        strata.main(["pin", str(set_path), "--machine-config", str(machine.path), "--force"])
        == 0
    )


# -- ids hap.py cannot carry, I/O, and malformed pins ------------------------------------


@pytest.mark.parametrize("stratum_id", ["has,comma", "has:colon", "a;b", "a=b", "a|b", "has space"])
def test_a_stratum_id_hap_py_cannot_carry_intact_is_refused(
    tmp_path: Path, stratum_id: str
) -> None:
    write_release(tmp_path / "src" / "release", rows=(*INDEX_ROWS, (stratum_id, "Other/x.bed")))
    machine = load_machine_config(write_machine(tmp_path))

    with pytest.raises(InputValidationError) as raised:
        resolved(tmp_path, machine, common=[{"directory": "Other"}])

    assert code_of(raised) == "STRATIFICATION_ID_INVALID"
    assert repr(stratum_id) in str(raised.value)


def test_an_unsafe_id_the_set_does_not_select_is_left_alone(tmp_path: Path) -> None:
    write_release(tmp_path / "src" / "release", rows=(*INDEX_ROWS, ("a,b", "Other/x.bed")))
    machine = load_machine_config(write_machine(tmp_path))

    assert resolved(tmp_path, machine).common_ids


@pytest.mark.parametrize(
    "pins", ["fixture_set.yaml", "./fixture_set.yaml", "../config/fixture_set.yaml"]
)
def test_pins_that_are_the_set_file_itself_are_refused(tmp_path: Path, pins: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_set(tmp_path, pins=pins))

    assert code_of(raised) == "STRATIFICATION_SET_INVALID"
    assert "pins" in str(raised.value)


@pytest.mark.parametrize("text", ["- a list\n", "just text\n", "key: [unclosed\n"])
def test_a_set_file_that_is_not_a_mapping_is_refused(tmp_path: Path, text: str) -> None:
    path = tmp_path / "set.yaml"
    path.write_text(text, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(path)

    assert code_of(raised) == "STRATIFICATION_SET_INVALID"


_HEADER = (
    "# schema_version\tstratification-pins-v1\n# set\tfixture_set\n"
    "# source\tfixture_release\n# index_sha256\t" + "a" * 64 + "\n"
)
_COLUMNS = "stratum_id\tpath\tbytes\tsha256\tsamples\n"
_ROW = "map_low\tMappability/map_low.bed\t12\t" + "b" * 64 + "\tsampleA\n"


@pytest.mark.parametrize(
    "text",
    [
        "",
        _COLUMNS + _ROW,
        _HEADER,
        _HEADER.replace("# source\tfixture_release\n", "") + _COLUMNS + _ROW,
        _HEADER + "# extra\tvalue\n" + _COLUMNS + _ROW,
        _HEADER + "# set\tagain\n" + _COLUMNS + _ROW,
        _HEADER.replace("# set\t", "# set ") + _COLUMNS + _ROW,
        _HEADER.replace("pins-v1", "pins-v0") + _COLUMNS + _ROW,
        _HEADER + _COLUMNS.replace("bytes", "size") + _ROW,
        _HEADER + _COLUMNS + _ROW.replace("\tsampleA", ""),
        _HEADER + _COLUMNS + _ROW.replace("\n", "\textra\n"),
        _HEADER + _COLUMNS + _ROW.replace("\t12\t", "\t-12\t"),
        _HEADER + _COLUMNS + _ROW.replace("\t12\t", "\t1.5\t"),
        _HEADER + _COLUMNS + _ROW.replace("\t12\t", "\t\u0661\u0662\t"),
        _HEADER + _COLUMNS + _ROW.replace("b" * 64, "not-a-sha"),
        _HEADER + _COLUMNS + _ROW.replace("map_low\t", "\t", 1),
    ],
)
def test_a_pins_file_of_any_other_shape_is_refused(tmp_path: Path, text: str) -> None:
    path = tmp_path / "pins.tsv"
    path.write_text(text, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.parse_pins(path)

    assert code_of(raised) == "STRATIFICATION_PINS_INVALID"


def test_a_well_formed_pins_file_parses(tmp_path: Path) -> None:
    path = tmp_path / "pins.tsv"
    path.write_text(_HEADER + _COLUMNS + _ROW, encoding="utf-8")

    pins = strata.parse_pins(path)

    assert pins.set_name == "fixture_set" and pins.source == "fixture_release"
    assert pins.strata[0].size == 12 and pins.strata[0].samples == ("sampleA",)


def test_a_pinned_stratum_whose_file_is_gone_is_refused(
    tmp_path: Path, machine, release: Path
) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    (release.parent / "Mappability" / "map_low.bed").unlink()

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_PIN_MISMATCH"
    assert "map_low" in str(raised.value) and "absent" in str(raised.value)


def test_pinning_a_selection_whose_file_is_missing_is_refused(
    tmp_path: Path, machine, release: Path
) -> None:
    (release.parent / "Repeats" / "rep_tandem.bed.gz").unlink()

    with pytest.raises(InputValidationError) as raised:
        strata.pin_stratification_set(write_set(tmp_path), machine)

    assert code_of(raised) == "STRATIFICATION_INDEX_FILE_MISSING"
    assert "rep_tandem" in str(raised.value)


def test_verifying_against_an_absent_index_names_it(tmp_path: Path, machine, release) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    release.unlink()

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=("sampleA",))

    assert code_of(raised) == "STRATIFICATION_INDEX_UNREADABLE"


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads a file whatever its mode")
@pytest.mark.parametrize("command", ["pin", "verify"])
def test_a_stratum_that_cannot_be_read_is_refused_by_its_code(
    tmp_path: Path, machine, release: Path, command: str
) -> None:
    set_path = write_set(tmp_path)
    if command == "verify":
        strata.pin_stratification_set(set_path, machine)
    bed = release.parent / "Mappability" / "map_low.bed"
    bed.chmod(0)
    try:
        with pytest.raises(InputValidationError) as raised:
            if command == "pin":
                strata.pin_stratification_set(set_path, machine)
            else:
                strata.load_verified_stratification_set(set_path, machine, samples=None)
    finally:
        bed.chmod(0o644)

    assert code_of(raised) == "STRATIFICATION_FILE_UNREADABLE"
    assert str(bed) in str(raised.value)


def test_a_directory_selector_does_not_match_an_entry_that_is_the_directory() -> None:
    selector = strata.Selector(where="common[0]", directory="Repeats")

    assert not selector.matches(strata.IndexEntry("odd", "Repeats"))
    assert selector.matches(strata.IndexEntry("even", "Repeats/even.bed"))


# -- a selection that changed: the branches only a hand edit or a rename reach ------------


def test_a_source_renamed_to_the_same_index_is_a_changed_selection(tmp_path: Path) -> None:
    write_release(tmp_path / "src" / "release")
    machine = load_machine_config(
        write_machine(
            tmp_path, extra='  renamed_release:\n    index: "${source}/release/index.tsv"\n'
        )
    )
    strata.pin_stratification_set(write_set(tmp_path), machine)

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(
            write_set(tmp_path, source="renamed_release"), machine, samples=None
        )

    assert code_of(raised) == "STRATIFICATION_SELECTION_CHANGED"
    assert "source was fixture_release" in str(raised.value)


@pytest.mark.parametrize("edit", ["path", "order"])
def test_a_pins_file_edited_by_hand_is_a_changed_selection(
    tmp_path: Path, machine, edit: str
) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    pins_path = set_path.parent / "fixture_set.pins.tsv"
    lines = pins_path.read_text(encoding="utf-8").splitlines(keepends=True)
    if edit == "path":
        lines = [line.replace("Repeats/rep_tandem", "Repeats/other") for line in lines]
    else:
        lines[5], lines[6] = lines[6], lines[5]
    pins_path.write_text("".join(lines), encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=None)

    assert code_of(raised) == "STRATIFICATION_SELECTION_CHANGED"
    assert ("rep_tandem was" if edit == "path" else "another order") in str(raised.value)


# -- the source's reference ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("declared", "run", "refused"),
    [("ref_a", "ref_b", True), ("ref_a", "ref_a", False), (None, "ref_b", False)],
)
def test_a_source_of_another_reference_is_refused(
    tmp_path: Path, release: Path, declared, run, refused
) -> None:
    extra = "" if declared is None else f"    reference: {declared}\n"
    machine = load_machine_config(write_machine(tmp_path, extra=extra))
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)

    if refused:
        with pytest.raises(InputValidationError) as raised:
            strata.load_verified_stratification_set(
                set_path, machine, samples=None, reference=run
            )
        assert code_of(raised) == "STRATIFICATION_SOURCE_REFERENCE_MISMATCH"
        assert "ref_a" in str(raised.value) and "ref_b" in str(raised.value)
    else:
        assert strata.load_verified_stratification_set(
            set_path, machine, samples=None, reference=run
        ).name == "fixture_set"


# -- what makes a sample's hap.py outputs reusable -------------------------------------------


def _verified(tmp_path: Path, machine, **overrides):
    set_path = write_set(tmp_path, **overrides)
    strata.pin_stratification_set(set_path, machine, force=True)
    return strata.load_verified_stratification_set(set_path, machine, samples=None)


def _record_of(tmp_path: Path, verified, sample_id: str = "sampleA") -> Path:
    """A record as a stratified hap.py run of the sample leaves it."""
    happy_file = happy_stratification_file(
        tmp_path / "out", verified, sample_id, spell=lambda path: str(path)
    )
    record_path = tmp_path / "run.stratification.json"
    write_happy_stratification_record(
        record_path, happy_stratification_record(verified, sample_id, happy_file)
    )
    return record_path


def test_a_record_matches_the_strata_it_was_made_with(tmp_path: Path, machine) -> None:
    verified = _verified(tmp_path, machine)
    record = _record_of(tmp_path, verified)

    assert happy_stratification_matches(record, verified, "sampleA")
    assert not happy_stratification_matches(record, verified, "sampleB")
    assert not happy_stratification_matches(tmp_path / "absent.json", verified, "sampleA")


@pytest.mark.parametrize(
    "overrides",
    [
        {"name": "renamed_set"},
        {
            "samples": {
                "sampleA": [{"directory": "PerSample", "id_glob": "sampleA_*"}],
                "sampleB": [{"directory": "PerSample", "id_glob": "sampleB_*"}],
                "sampleC": [{"id": "sampleC_cnv"}],
            }
        },
        {"samples": {"sampleA": [{"directory": "PerSample", "id_glob": "sampleA_*"}]}},
    ],
    ids=["set renamed", "sample added", "other sample dropped"],
)
def test_what_is_not_the_sample_s_strata_does_not_invalidate_its_outputs(
    tmp_path: Path, machine, overrides
) -> None:
    record = _record_of(tmp_path, _verified(tmp_path, machine))

    later = _verified(tmp_path, machine, **overrides)

    assert happy_stratification_matches(record, later, "sampleA")


def test_another_sample_s_stratum_changing_does_not_invalidate_the_outputs(
    tmp_path: Path, machine, release: Path
) -> None:
    record = _record_of(tmp_path, _verified(tmp_path, machine))
    (release.parent / "PerSample" / "sampleB_cnv.bed").write_text("ctgB\t0\t99\n")

    assert happy_stratification_matches(record, _verified(tmp_path, machine), "sampleA")


def test_the_release_reached_through_another_path_reuses_the_outputs(
    tmp_path: Path, machine, release: Path
) -> None:
    """Where the files lie -- another root, absolute or relative, another
    workspace -- and so the TSV hap.py read, are not the strata."""
    first = _verified(tmp_path, machine)
    record = _record_of(tmp_path, first)
    shutil.copytree(release.parent, tmp_path / "elsewhere" / "release")
    moved = load_machine_config(
        write_machine(
            tmp_path,
            index=str(tmp_path / "elsewhere" / "release" / "index.tsv"),
            name="moved.yaml",
        )
    )
    set_path = write_set(tmp_path)
    second = strata.load_verified_stratification_set(set_path, moved, samples=None)

    assert second.strata("sampleA")[0].file != first.strata("sampleA")[0].file
    happy = [
        happy_stratification_file(tmp_path, verified, "sampleA", spell=str)
        for verified in (first, second)
    ]
    assert isinstance(happy[0], HappyStratificationFile) and happy[0].sha256 != happy[1].sha256
    assert happy_stratification_matches(record, second, "sampleA")


@pytest.mark.parametrize("change", ["content", "removed", "added", "order", "schema"])
def test_any_change_to_the_sample_s_strata_invalidates_its_outputs(
    tmp_path: Path, machine, release: Path, change: str
) -> None:
    record = _record_of(tmp_path, _verified(tmp_path, machine))
    overrides: dict = {}
    if change == "content":
        (release.parent / "Mappability" / "map_low.bed").write_text("ctgA\t1\t2\n")
    elif change == "removed":
        overrides = {"common": [{"directory": "Repeats"}]}
    elif change == "added":
        overrides = {"common": [{"directory": "Repeats"}, {"directory": "Mappability"}]}
    elif change == "order":
        lines = release.read_text(encoding="utf-8").splitlines(keepends=True)
        lines[0], lines[1] = lines[1], lines[0]
        release.write_text("".join(lines), encoding="utf-8")
    else:
        text = record.read_text(encoding="utf-8")
        record.write_text(text.replace("record-v1", "record-v0"), encoding="utf-8")

    assert not happy_stratification_matches(
        record, _verified(tmp_path, machine, **overrides), "sampleA"
    )


def test_the_verify_command_reports_the_counts(tmp_path: Path, machine, capsys) -> None:
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)

    assert strata.main(["verify", str(set_path), "--machine-config", str(machine.path)]) == 0

    out = capsys.readouterr().out
    assert "set:    fixture_set (source fixture_release)" in out
    assert "common: 3 strata" in out
    assert "sampleA: 5 strata (2 of its own)" in out
    assert "OK: every stratum matches its pin" in out


# -- sampling strata (stratification-set-v2) ---------------------------------------------

SAMPLING = {
    "rep_tandem": {"priority": 2},
    "rep_homopolymer": {"priority": 1},
    "map_low": {"priority": 3},
}


def write_v2_set(tmp_path: Path, sampling=None, **overrides) -> Path:
    mapping = {"schema_version": "stratification-set-v2", **overrides}
    if sampling is not None:
        mapping["sampling"] = sampling
    return write_set(tmp_path, **mapping)


def test_a_v1_set_has_no_sampling_strata(tmp_path: Path) -> None:
    definition = strata.load_stratification_set(write_set(tmp_path))

    assert definition.schema_version == "stratification-set-v1"
    assert definition.sampling == ()


def test_a_v2_set_lists_its_sampling_strata_by_priority(tmp_path: Path) -> None:
    definition = strata.load_stratification_set(write_v2_set(tmp_path, SAMPLING))

    assert definition.schema_version == "stratification-set-v2"
    assert definition.sampling == (
        strata.SamplingStratum("rep_homopolymer", priority=1),
        strata.SamplingStratum("rep_tandem", priority=2),
        strata.SamplingStratum("map_low", priority=3),
    )


@pytest.mark.parametrize("sampling", [None, {}])
def test_a_v2_set_without_sampling_strata_is_a_v1_set(tmp_path: Path, machine, sampling) -> None:
    set_path = write_v2_set(tmp_path, sampling)
    if sampling is None:
        assert "sampling" not in set_path.read_text(encoding="utf-8")

    definition = strata.load_stratification_set(set_path)

    assert definition.sampling == ()
    strata.pin_stratification_set(set_path, machine)


def test_sampling_strata_are_a_key_of_v2_only(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_set(tmp_path, sampling=SAMPLING))

    assert code_of(raised) == "STRATIFICATION_SET_INVALID"
    assert "stratification-set-v2" in str(raised.value)


@pytest.mark.parametrize(
    "sampling",
    [
        ["rep_tandem"],
        "rep_tandem",
        {"rep_tandem": None},
        {"rep_tandem": 3},
        {"rep_tandem": {}},
        {"rep_tandem": {"weight": 2}},
        {"rep_tandem": {"priority": 1, "weight": 2}},
        {"rep_tandem": {"priority": True}},
        {"rep_tandem": {"priority": 0}},
        {"rep_tandem": {"priority": "1"}},
        {"rep_tandem": {"priority": 1.5}},
        {"rest": {"priority": 1}},
        {3: {"priority": 1}},
        {"": {"priority": 1}},
        {"   ": {"priority": 1}},
    ],
)
def test_a_malformed_sampling_block_is_refused(tmp_path: Path, sampling) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_v2_set(tmp_path, sampling))

    assert code_of(raised) == "STRATIFICATION_SAMPLING_INVALID"
    assert "sampling" in str(raised.value)


def test_two_sampling_strata_of_one_priority_are_refused(tmp_path: Path) -> None:
    sampling = {"rep_tandem": {"priority": 2}, "rep_homopolymer": {"priority": 2}}

    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_v2_set(tmp_path, sampling))

    assert code_of(raised) == "STRATIFICATION_SAMPLING_PRIORITY_DUPLICATE"
    assert "rep_tandem" in str(raised.value) and "rep_homopolymer" in str(raised.value)


def test_a_sampling_stratum_the_set_does_not_select_is_refused(tmp_path: Path, machine) -> None:
    # map_high is in the index, but no selector of the set picks it.
    set_path = write_v2_set(tmp_path, {"map_high": {"priority": 1}})

    with pytest.raises(InputValidationError) as raised:
        strata.pin_stratification_set(set_path, machine)

    assert code_of(raised) == "STRATIFICATION_SAMPLING_STRATUM_UNSELECTED"
    assert "map_high" in str(raised.value)


def test_a_sampling_stratum_only_some_samples_get_is_refused(tmp_path: Path, machine) -> None:
    """One frame and one draw serve every sample, so a sampling stratum must
    be one every sample gets."""
    set_path = write_v2_set(tmp_path, {"sampleA_cnv": {"priority": 1}})

    with pytest.raises(InputValidationError) as raised:
        strata.pin_stratification_set(set_path, machine)

    assert code_of(raised) == "STRATIFICATION_SAMPLING_STRATUM_NOT_COMMON"
    assert "sampleA_cnv" in str(raised.value) and "sampleB" in str(raised.value)


def test_sampling_strata_change_no_pin(tmp_path: Path, machine) -> None:
    """The sampling block changes no file and no selection: a v1 set's pins
    stay valid when it becomes v2, and re-pinning writes the same file."""
    set_path = write_set(tmp_path)
    strata.pin_stratification_set(set_path, machine)
    pins_path = set_path.parent / "fixture_set.pins.tsv"
    before = pins_path.read_text(encoding="utf-8")

    write_v2_set(tmp_path, SAMPLING)
    verified = strata.load_verified_stratification_set(set_path, machine, samples=None)
    strata.pin_stratification_set(set_path, machine)

    assert pins_path.read_text(encoding="utf-8") == before
    assert [s.stratum_id for s in verified.sampling] == ["rep_homopolymer", "rep_tandem", "map_low"]
    assert verified.stratum_file("rep_tandem") == (
        tmp_path / "src" / "release" / "Repeats" / "rep_tandem.bed.gz"
    )


def test_a_v2_set_is_verified_against_its_pins_like_a_v1_set(tmp_path: Path, machine) -> None:
    set_path = write_v2_set(tmp_path, SAMPLING)
    strata.pin_stratification_set(set_path, machine)
    bed = tmp_path / "src" / "release" / "Repeats" / "rep_tandem.bed.gz"
    bed.write_text("ctgA\t0\t1\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        strata.load_verified_stratification_set(set_path, machine, samples=None)

    assert code_of(raised) == "STRATIFICATION_PIN_MISMATCH"


def test_the_verify_command_reports_the_sampling_strata(
    tmp_path: Path, machine, capsys
) -> None:
    set_path = write_v2_set(tmp_path, SAMPLING)
    strata.pin_stratification_set(set_path, machine)

    assert strata.main(["verify", str(set_path), "--machine-config", str(machine.path)]) == 0

    out = capsys.readouterr().out
    assert "sampling: 3 strata by priority: rep_homopolymer, rep_tandem, map_low" in out


def test_booster_sizes_are_not_kept_in_the_set(tmp_path: Path) -> None:
    """A booster's size is a draw design's, given to the sampler: a set that
    still carries cells_per_draw is refused, and says where it went."""
    sampling = {"rep_tandem": {"priority": 1, "cells_per_draw": 40}}

    with pytest.raises(InputValidationError) as raised:
        strata.load_stratification_set(write_v2_set(tmp_path, sampling))

    assert code_of(raised) == "STRATIFICATION_SAMPLING_INVALID"
    assert "--cells-per-draw" in str(raised.value)


def test_the_pin_command_reports_the_sampling_strata(tmp_path: Path, machine, capsys) -> None:
    set_path = write_v2_set(tmp_path, SAMPLING)

    assert strata.main(["pin", str(set_path), "--machine-config", str(machine.path)]) == 0

    out = capsys.readouterr().out
    assert "sampling: 3 strata by priority: rep_homopolymer, rep_tandem, map_low" in out
    assert "pinned: " in out


# -- group labels, and what a per-stratum table's sidecar records ----------------------


def test_a_selector_s_group_label_names_what_it_selects_and_is_not_pinned(
    tmp_path: Path, machine
) -> None:
    labelled = _verified(
        tmp_path,
        machine,
        common=[
            {"directory": "Repeats", "id_glob": "rep_h*", "group": "homopolymers"},
            {"directory": "Repeats", "id_glob": "rep_t*"},
            {"id": "map_low", "group": "low mappability"},
        ],
    )
    pins = labelled.pins_path.read_text(encoding="utf-8")

    assert labelled.stratum_index() == [
        {"stratum_id": "rep_homopolymer", "path": "Repeats/rep_homopolymer.bed", "group": "homopolymers"},
        {"stratum_id": "rep_tandem", "path": "Repeats/rep_tandem.bed.gz", "group": None},
        {"stratum_id": "map_low", "path": "Mappability/map_low.bed", "group": "low mappability"},
        {"stratum_id": "sampleA_cnv", "path": "PerSample/sampleA_cnv.bed", "group": None},
        {"stratum_id": "sampleA_sv", "path": "PerSample/sampleA_sv.bed", "group": None},
        {"stratum_id": "sampleB_cnv", "path": "PerSample/sampleB_cnv.bed", "group": None},
    ]
    # The same selection without labels pins the same bytes.
    unlabelled = _verified(
        tmp_path,
        machine,
        common=[
            {"directory": "Repeats", "id_glob": "rep_h*"},
            {"directory": "Repeats", "id_glob": "rep_t*"},
            {"id": "map_low"},
        ],
    )
    assert unlabelled.pins_path.read_text(encoding="utf-8") == pins
    assert all(entry["group"] is None for entry in unlabelled.stratum_index())


def test_a_sample_selector_labels_a_stratum_only_it_selects(tmp_path: Path, machine) -> None:
    verified = _verified(
        tmp_path,
        machine,
        samples={
            "sampleA": [{"directory": "PerSample", "id_glob": "sampleA_*", "group": "own"}],
            "sampleB": [{"directory": "PerSample", "id_glob": "sampleB_*"}],
        },
    )

    groups = {entry["stratum_id"]: entry["group"] for entry in verified.stratum_index()}
    assert groups["sampleA_cnv"] == "own"
    assert groups["sampleB_cnv"] is None
