"""A calling BED of whole contigs, written from a reference's .fai.

A study that calls whole chromosomes rather than a sample's confident regions
needs that choice as a region file like any other: named in the machine
configuration, pinned in its interval manifest. These tests build one from
synthetic .fai files: the contigs chosen by name or by a regex that must match
a whole name, in the .fai's order, each from 0 to its length; anything the
selection cannot mean -- an unknown contig, nothing matched, a malformed .fai
-- refused before a byte is written; and the pin printed for the study to
paste, equal to what ``--check`` will compute over the file.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline.contig_bed import (
    Contig,
    build_contig_bed,
    contig_bed_text,
    main,
    parse_fai,
    select_contigs,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import region_extent

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "build_contig_bed.py"
AUTOSOMES = "chr([1-9]|1[0-9]|2[0-2])"
# A reference's .fai in its own order, which is not a sorted one: chr10 before
# chr2, decoys and alternates among the primary contigs.
FAI = (
    "chr1\t248956422\t112\t70\t71\n"
    "chr10\t133797422\t253105752\t70\t71\n"
    "chr2\t242193529\t388816380\t70\t71\n"
    "chr2_KI270715v1_random\t161471\t634464007\t70\t71\n"
    "chr22\t50818468\t634627802\t70\t71\n"
    "chrX\t156040895\t686174394\t70\t71\n"
    "chrUn_GL000220v1\t161802\t844435101\t70\t71\n"
    "chr23\t1000\t844599300\t70\t71\n"
)


def write_fai(tmp_path: Path, text: str = FAI) -> Path:
    path = tmp_path / "ref.fa.fai"
    path.write_text(text, encoding="utf-8")
    return path


# -- the pure logic --------------------------------------------------------------------


def test_a_fai_is_read_in_its_own_order() -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    assert [contig.name for contig in contigs][:3] == ["chr1", "chr10", "chr2"]
    assert contigs[0] == Contig(name="chr1", length=248956422)


@pytest.mark.parametrize(
    ("lines", "line_number", "why"),
    [
        ("chr1\t248956422\n", 2, "fields"),
        ("chr1 248956422 112 70 71\n", 2, "fields"),
        ("chr1\t248956422\t112\t70\t71\t0\textra\n", 2, "fields"),
        ("chr1\tlong\t112\t70\t71\n", 2, "length"),
        ("chr1\t0\t112\t70\t71\n", 2, "length"),
        ("chr1\t-5\t112\t70\t71\n", 2, "length"),
        # A digit to str.isdigit, not to int(): it must not reach int().
        ("chr1\t1\u00b2\t112\t70\t71\n", 2, "length"),
        ("\t10\t112\t70\t71\n", 2, "name"),
        ("chr1\t10\t112\t70\t71\nchr1\t20\t300\t70\t71\n", 3, "twice"),
    ],
    ids=[
        "too few fields", "spaces", "seven fields", "length not a number", "zero",
        "negative", "superscript digit", "no name", "dup",
    ],
)
def test_a_malformed_fai_line_is_refused_naming_file_and_line(
    lines: str, line_number: int, why: str
) -> None:
    text = "chrM\t16569\t6\t70\t71\n" + lines

    with pytest.raises(InputValidationError) as raised:
        parse_fai(text, source="ref.fa.fai")

    assert raised.value.code == "CONTIG_BED_FAI_INVALID"
    assert f"ref.fa.fai line {line_number}:" in str(raised.value)
    assert raised.value.context["line"] == line_number
    assert why in str(raised.value)


def test_a_fastq_index_line_of_six_fields_is_read() -> None:
    assert parse_fai("chr1\t10\t6\t10\t11\t18\n", source="reads.fq.fai") == [
        Contig("chr1", 10)
    ]


def test_named_contigs_come_out_in_the_fai_s_order_not_the_command_s() -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    selected = select_contigs(contigs, names=["chrX", "chr2", "chr1"], source="ref.fa.fai")

    assert [contig.name for contig in selected] == ["chr1", "chr2", "chrX"]


def test_a_regex_must_match_the_whole_contig_name() -> None:
    """chr2_KI270715v1_random starts like chr2 and chr23 like chr2; neither is
    an autosome, and a search rather than a full match would take both."""
    contigs = parse_fai(FAI, source="ref.fa.fai")

    selected = select_contigs(contigs, pattern=AUTOSOMES, source="ref.fa.fai")

    assert [contig.name for contig in selected] == ["chr1", "chr10", "chr2", "chr22"]


def test_a_named_contig_the_fai_lacks_is_refused_naming_it() -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    with pytest.raises(InputValidationError) as raised:
        select_contigs(contigs, names=["chr1", "1", "chrY"], source="ref.fa.fai")

    assert raised.value.code == "CONTIG_BED_CONTIG_UNKNOWN"
    assert raised.value.context["unknown"] == ["1", "chrY"]
    assert "ref.fa.fai" in str(raised.value)


def test_a_regex_that_matches_nothing_is_refused() -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    with pytest.raises(InputValidationError) as raised:
        select_contigs(contigs, pattern="[0-9]+", source="ref.fa.fai")

    assert raised.value.code == "CONTIG_BED_SELECTION_EMPTY"
    assert "[0-9]+" in str(raised.value)


def test_an_empty_fai_selects_nothing_and_is_refused() -> None:
    contigs = parse_fai("", source="ref.fa.fai")

    with pytest.raises(InputValidationError) as raised:
        select_contigs(contigs, pattern=AUTOSOMES, source="ref.fa.fai")

    assert contigs == []
    assert raised.value.code == "CONTIG_BED_SELECTION_EMPTY"


@pytest.mark.parametrize(
    "selection",
    [{}, {"names": ["chr1"], "pattern": "chr1"}, {"names": []}],
    ids=["neither", "both", "no names"],
)
def test_exactly_one_selection_is_required(selection: dict) -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    with pytest.raises(InputValidationError) as raised:
        select_contigs(contigs, source="ref.fa.fai", **selection)

    assert raised.value.code == "CONTIG_BED_SELECTION_MISSING"


def test_an_invalid_regex_is_refused() -> None:
    contigs = parse_fai(FAI, source="ref.fa.fai")

    with pytest.raises(InputValidationError) as raised:
        select_contigs(contigs, pattern="chr(", source="ref.fa.fai")

    assert raised.value.code == "CONTIG_BED_REGEX_INVALID"


def test_each_contig_is_one_line_from_zero_to_its_length() -> None:
    text = contig_bed_text([Contig("chr1", 248956422), Contig("chr10", 133797422)])

    assert text == "chr1\t0\t248956422\nchr10\t0\t133797422\n"


# -- the file and its pin ----------------------------------------------------------------


def test_the_bed_is_written_and_its_pin_is_what_check_computes(tmp_path: Path) -> None:
    output = tmp_path / "intervals" / "autosomes.bed"

    entry = build_contig_bed(
        fai=write_fai(tmp_path), output=output, pattern=AUTOSOMES, force=False
    )

    assert output.read_text(encoding="utf-8") == (
        "chr1\t0\t248956422\n"
        "chr10\t0\t133797422\n"
        "chr2\t0\t242193529\n"
        "chr22\t0\t50818468\n"
    )
    assert entry == {
        "sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        **region_extent(output),
    }


def test_an_existing_output_is_refused_unless_forced(tmp_path: Path) -> None:
    fai = write_fai(tmp_path)
    output = tmp_path / "autosomes.bed"
    output.write_text("kept\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        build_contig_bed(fai=fai, output=output, names=["chr1"], force=False)
    assert raised.value.code == "CONTIG_BED_OUTPUT_EXISTS"
    assert "--force" in str(raised.value)
    assert output.read_text(encoding="utf-8") == "kept\n"

    build_contig_bed(fai=fai, output=output, names=["chr1"], force=True)
    assert output.read_text(encoding="utf-8") == "chr1\t0\t248956422\n"


def test_a_forced_run_whose_selection_is_refused_keeps_the_old_output(tmp_path: Path) -> None:
    output = tmp_path / "autosomes.bed"
    output.write_text("kept\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        build_contig_bed(fai=write_fai(tmp_path), output=output, names=["chrY"], force=True)

    assert raised.value.code == "CONTIG_BED_CONTIG_UNKNOWN"
    assert output.read_text(encoding="utf-8") == "kept\n"


def test_an_output_that_cannot_be_written_is_refused_with_a_code(tmp_path: Path) -> None:
    """A directory named as --output, even with --force, or a parent that is a
    file: refused naming it, not a traceback."""
    fai = write_fai(tmp_path)
    directory = tmp_path / "a_directory"
    directory.mkdir()
    (tmp_path / "a_file").write_text("x\n", encoding="utf-8")

    for output in (directory, tmp_path / "a_file" / "out.bed"):
        with pytest.raises(InputValidationError) as raised:
            build_contig_bed(fai=fai, output=output, names=["chr1"], force=True)
        assert raised.value.code == "CONTIG_BED_OUTPUT_UNWRITABLE"
        assert str(output) in str(raised.value)


def test_the_command_reports_an_unwritable_output_with_its_code(tmp_path: Path, capsys) -> None:
    (tmp_path / "a_directory").mkdir()

    code = main(
        [
            "--fai", str(write_fai(tmp_path)), "--contigs", "chr1",
            "--output", str(tmp_path / "a_directory"), "--force",
        ]
    )

    assert code == 2
    assert "ERROR [CONTIG_BED_OUTPUT_UNWRITABLE]" in capsys.readouterr().err


def test_a_refused_selection_writes_nothing(tmp_path: Path) -> None:
    output = tmp_path / "autosomes.bed"

    with pytest.raises(InputValidationError):
        build_contig_bed(fai=write_fai(tmp_path), output=output, names=["chrY"], force=False)

    assert not output.exists()


def test_a_missing_fai_is_refused_naming_it(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        build_contig_bed(
            fai=tmp_path / "absent.fai",
            output=tmp_path / "out.bed",
            names=["chr1"],
            force=False,
        )

    assert raised.value.code == "CONTIG_BED_FAI_INVALID"
    assert "absent.fai" in str(raised.value)


# -- the command line ----------------------------------------------------------------------


def test_the_command_prints_the_manifest_entry_to_paste(tmp_path: Path, capsys) -> None:
    output = tmp_path / "grch38_autosomes.bed"

    code = main(
        [
            "--fai", str(write_fai(tmp_path)),
            "--contig-regex", AUTOSOMES,
            "--output", str(output),
        ]
    )

    assert code == 0
    sha256 = hashlib.sha256(output.read_bytes()).hexdigest()
    bases = 248956422 + 133797422 + 242193529 + 50818468
    assert capsys.readouterr().out == (
        "  grch38_autosomes:\n"
        f"    sha256: {sha256}\n"
        "    intervals: 4\n"
        "    contigs: 4\n"
        f"    bases: {bases}\n"
    )


def test_the_printed_entry_pasted_into_a_manifest_passes_the_toolkit_s_pin_check(
    tmp_path: Path, capsys
) -> None:
    """What --check will do with it: a machine configuration naming the BED,
    and the manifest holding exactly what was printed."""
    from snp_pipeline.project_config import load_machine_config, verify_intervals

    output = tmp_path / "data" / "intervals" / "grch38_autosomes.bed"
    assert main(
        ["--fai", str(write_fai(tmp_path)), "--contig-regex", AUTOSOMES, "--output", str(output)]
    ) == 0
    manifest = tmp_path / "intervals.manifest.yaml"
    manifest.write_text("intervals:\n" + capsys.readouterr().out, encoding="utf-8")
    machine_path = tmp_path / "machine.yaml"
    machine_path.write_text(
        yaml.safe_dump(
            {
                "machine": {"id": "fixture"},
                "roots": {"source": str(tmp_path), "data": str(tmp_path / "data"),
                          "results": str(tmp_path / "results")},
                "intervals": {"grch38_autosomes": "${data}/intervals/grch38_autosomes.bed"},
            }
        ),
        encoding="utf-8",
    )
    machine = load_machine_config(machine_path)

    verify_intervals(machine.intervals, manifest_path=manifest)

    # And a changed file is caught by that same check.
    output.write_text(output.read_text(encoding="utf-8") + "chrX\t0\t10\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as raised:
        verify_intervals(machine.intervals, manifest_path=manifest)
    assert raised.value.code == "INTERVAL_CHECKSUM_MISMATCH"


def test_the_command_takes_an_interval_name_for_the_entry(tmp_path: Path, capsys) -> None:
    output = tmp_path / "out.bed"

    assert main(
        [
            "--fai", str(write_fai(tmp_path)),
            "--contigs", "chr1", "chrX",
            "--output", str(output),
            "--interval-name", "calling_chr1_x",
        ]
    ) == 0

    assert set(yaml.safe_load(capsys.readouterr().out)) == {"calling_chr1_x"}


def test_the_command_reports_a_refusal_with_its_code(tmp_path: Path, capsys) -> None:
    code = main(
        [
            "--fai", str(write_fai(tmp_path)),
            "--contigs", "chrY",
            "--output", str(tmp_path / "out.bed"),
        ]
    )

    assert code == 2
    assert "ERROR [CONTIG_BED_CONTIG_UNKNOWN]" in capsys.readouterr().err


@pytest.mark.parametrize(
    "selection",
    [[], ["--contigs", "chr1", "--contig-regex", "chr1"]],
    ids=["neither", "both"],
)
def test_the_command_requires_exactly_one_selection(
    tmp_path: Path, capsys, selection: list[str]
) -> None:
    with pytest.raises(SystemExit) as raised:
        main(["--fai", str(write_fai(tmp_path)), "--output", str(tmp_path / "o.bed"), *selection])

    assert raised.value.code == 2
    assert "--contig" in capsys.readouterr().err
    assert not (tmp_path / "o.bed").exists()


def test_the_thin_script_and_the_module_run_the_same_command(tmp_path: Path) -> None:
    fai = write_fai(tmp_path)
    for runner, name in (([str(SCRIPT)], "script.bed"), (["-m", "snp_pipeline.contig_bed"], "m.bed")):
        completed = subprocess.run(
            [
                sys.executable, *runner,
                "--fai", str(fai), "--contigs", "chr22", "--output", str(tmp_path / name),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert completed.returncode == 0, completed.stderr
        assert (tmp_path / name).read_text(encoding="utf-8") == "chr22\t0\t50818468\n"
