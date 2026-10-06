"""Which samples a page offers, and the colour it draws each one in.

The pages take any GIAB sample and any trio, so neither the samples a selector
offers nor the colours a figure draws them in can be a fixed HG002/HG003/HG004.
Both come from the samples the page's tables name.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

# Okabe-Ito, colour-blind safe. The first three are the colours HG002, HG003
# and HG004 were drawn in when the trio was fixed, so the Ashkenazi trio, in
# its sorted order, keeps them.
SAMPLE_PALETTE: tuple[str, ...] = (
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#E69F00",
    "#56B4E9",
    "#F0E442",
    "#000000",
)


def offered_samples(sample_ids: Iterable[str], *, fixed: str | None = None) -> list[str]:
    """The samples a page's selector offers: those its tables name, sorted.

    A page fixed to one sample (``GIAB_SAMPLE_ID``) whose tables name none still
    offers that one. Otherwise an empty table offers no sample: none is assumed.
    """
    offered = sorted(set(sample_ids))
    if not offered and fixed:
        return [fixed]
    return offered


def sample_colors(sample_ids: Sequence[str]) -> dict[str, str]:
    """One colour per sample, in the order given, from ``SAMPLE_PALETTE``.

    Distinct for up to as many samples as the palette holds; beyond that the
    palette repeats.
    """
    return {
        sample_id: SAMPLE_PALETTE[index % len(SAMPLE_PALETTE)]
        for index, sample_id in enumerate(dict.fromkeys(sample_ids))
    }
