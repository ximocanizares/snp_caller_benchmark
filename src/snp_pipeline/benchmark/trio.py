"""The family a study's samples belong to: which one is the child, and its parents.

GIAB benchmarks two trios -- the Ashkenazi one (HG002, son of HG003 and
HG004) and the Han Chinese one (HG005, son of HG006 and HG007) -- and samples
of no trio, such as HG001. Which trio a study measures is the study's to say:
a run config declares it (``trio:``), and a CLI takes it as
``--child-sample-id``, ``--father-sample-id`` and ``--mother-sample-id``. The
Ashkenazi trio is the default, because it is the trio every study before this
one measured; nothing else about the samples is assumed.

A sample outside the declared trio has no family role in it
(``NO_FAMILY_ROLE``): its accuracy is measured as any sample's is, and the
Mendelian analysis, which is a trio's by nature, never reads it.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping
from dataclasses import dataclass

from snp_pipeline.errors import InputValidationError

FAMILY_ROLES = ("child", "father", "mother")
# The family role an accuracy row carries for a sample outside the trio.
NO_FAMILY_ROLE = "none"


@dataclass(frozen=True)
class Trio:
    """A child and its two parents, by sample id."""

    child: str
    father: str
    mother: str

    def __post_init__(self) -> None:
        samples = (self.child, self.father, self.mother)
        if not all(isinstance(sample, str) and sample.strip() for sample in samples):
            raise InputValidationError(
                f"A trio names three samples, child, father and mother; got {samples!r}.",
                code="TRIO_INVALID",
                context={"trio": list(samples)},
            )
        if len(set(samples)) != len(samples):
            raise InputValidationError(
                f"A trio names three different samples; got {samples!r}.",
                code="TRIO_INVALID",
                context={"trio": list(samples)},
            )

    @property
    def samples(self) -> tuple[str, str, str]:
        """The three samples, child first, then father and mother."""
        return (self.child, self.father, self.mother)

    @property
    def roles(self) -> dict[str, str]:
        """Each sample's family role, child first."""
        return dict(zip(self.samples, FAMILY_ROLES, strict=True))

    def role(self, sample_id: str) -> str:
        """The family role of ``sample_id``, or ``NO_FAMILY_ROLE`` outside the trio."""
        return self.roles.get(sample_id, NO_FAMILY_ROLE)


DEFAULT_TRIO = Trio(child="HG002", father="HG003", mother="HG004")


def trio_from_mapping(value: object, *, source: str) -> Trio:
    """A trio from ``{child: ..., father: ..., mother: ...}``; ``source`` names where."""
    if not isinstance(value, Mapping) or set(map(str, value)) != set(FAMILY_ROLES):
        raise InputValidationError(
            f"{source} must map exactly child, father and mother to a sample id each; "
            f"got {value!r}.",
            code="TRIO_INVALID",
            context={"source": source},
        )
    try:
        return Trio(**{role: value[role] for role in FAMILY_ROLES})
    except InputValidationError as error:
        raise InputValidationError(
            f"{source}: {error}", code="TRIO_INVALID", context={"source": source}
        ) from error


def add_trio_arguments(parser: argparse.ArgumentParser) -> None:
    """``--child-sample-id``, ``--father-sample-id`` and ``--mother-sample-id``."""
    for role in FAMILY_ROLES:
        default = getattr(DEFAULT_TRIO, role)
        parser.add_argument(
            f"--{role}-sample-id",
            default=default,
            help=f"The trio's {role} (default: {default}, of the GIAB Ashkenazi trio).",
        )


def trio_from_arguments(args: argparse.Namespace) -> Trio:
    """The trio ``add_trio_arguments`` parsed."""
    return Trio(
        child=args.child_sample_id,
        father=args.father_sample_id,
        mother=args.mother_sample_id,
    )
