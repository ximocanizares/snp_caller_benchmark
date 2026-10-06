from __future__ import annotations

import argparse

import pytest

from snp_pipeline.benchmark.trio import (
    DEFAULT_TRIO,
    FAMILY_ROLES,
    NO_FAMILY_ROLE,
    Trio,
    add_trio_arguments,
    trio_from_arguments,
    trio_from_mapping,
)
from snp_pipeline.errors import InputValidationError


def test_the_default_trio_is_the_giab_ashkenazi_trio() -> None:
    assert DEFAULT_TRIO == Trio(child="HG002", father="HG003", mother="HG004")
    assert DEFAULT_TRIO.roles == {"HG002": "child", "HG003": "father", "HG004": "mother"}
    assert DEFAULT_TRIO.samples == ("HG002", "HG003", "HG004")


def test_another_trio_has_its_own_roles() -> None:
    """The Han Chinese trio is as much a GIAB trio as the Ashkenazi one."""
    trio = Trio(child="HG005", father="HG006", mother="HG007")

    assert trio.role("HG005") == "child"
    assert trio.role("HG006") == "father"
    assert trio.role("HG007") == "mother"
    # A sample outside the trio has no family role in it, whatever GIAB says.
    assert trio.role("HG002") == NO_FAMILY_ROLE
    assert NO_FAMILY_ROLE not in FAMILY_ROLES


@pytest.mark.parametrize(
    ("child", "father", "mother"),
    [("HG002", "HG002", "HG004"), ("HG002", "", "HG004"), ("HG002", "HG003", " ")],
)
def test_a_trio_needs_three_distinct_named_samples(child: str, father: str, mother: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        Trio(child=child, father=father, mother=mother)

    assert raised.value.code == "TRIO_INVALID"


def test_a_trio_is_read_from_a_mapping_of_its_three_roles() -> None:
    trio = trio_from_mapping(
        {"child": "HG005", "father": "HG006", "mother": "HG007"}, source="run.yaml: trio"
    )

    assert trio == Trio(child="HG005", father="HG006", mother="HG007")


@pytest.mark.parametrize(
    "value",
    [
        ["HG005", "HG006", "HG007"],
        {"child": "HG005", "father": "HG006"},
        {"child": "HG005", "father": "HG006", "mother": "HG007", "sibling": "HG008"},
        {"child": "HG005", "father": "HG006", "mother": 7},
    ],
)
def test_a_trio_mapping_names_exactly_the_three_roles(value: object) -> None:
    with pytest.raises(InputValidationError) as raised:
        trio_from_mapping(value, source="run.yaml: trio")

    assert raised.value.code == "TRIO_INVALID"
    assert "run.yaml: trio" in str(raised.value)


def test_trio_arguments_default_to_the_ashkenazi_trio() -> None:
    parser = argparse.ArgumentParser()
    add_trio_arguments(parser)

    assert trio_from_arguments(parser.parse_args([])) == DEFAULT_TRIO
    assert trio_from_arguments(
        parser.parse_args(
            [
                "--child-sample-id",
                "HG005",
                "--father-sample-id",
                "HG006",
                "--mother-sample-id",
                "HG007",
            ]
        )
    ) == Trio(child="HG005", father="HG006", mother="HG007")
