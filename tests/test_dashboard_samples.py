"""The samples a page offers and the colours it draws them in come from its tables.

The pages take any GIAB sample and any trio. The per-sample trio page offered
HG002 when its accuracy table named no sample, and the Mendelian page drew
HG002, HG003 and HG004 in fixed colours, so another trio's samples had none.
"""

from __future__ import annotations

from snp_pipeline.reporting.dashboard_samples import (
    SAMPLE_PALETTE,
    offered_samples,
    sample_colors,
)


def test_a_page_offers_the_samples_its_tables_name_sorted_once() -> None:
    assert offered_samples(["HG007", "HG005", "HG007", "HG006"]) == ["HG005", "HG006", "HG007"]


def test_an_empty_table_offers_no_sample() -> None:
    assert offered_samples([]) == []


def test_a_page_fixed_to_a_sample_offers_it_when_its_tables_name_none() -> None:
    assert offered_samples([], fixed="HG005") == ["HG005"]
    # The tables' samples come first; the page filters them to the fixed one.
    assert offered_samples(["HG005"], fixed="HG005") == ["HG005"]


def test_the_ashkenazi_trio_keeps_the_colours_it_was_drawn_in() -> None:
    assert sample_colors(("HG002", "HG003", "HG004")) == {
        "HG002": "#0072B2",
        "HG003": "#D55E00",
        "HG004": "#009E73",
    }


def test_any_trio_gets_a_colour_per_sample() -> None:
    colors = sample_colors(("HG005", "HG006", "HG007"))
    assert list(colors) == ["HG005", "HG006", "HG007"]
    assert len(set(colors.values())) == 3


def test_colours_are_distinct_up_to_the_palette_and_repeat_after_it() -> None:
    samples = [f"S{index}" for index in range(len(SAMPLE_PALETTE) + 1)]
    colors = sample_colors(samples)
    assert len(set(colors[sample] for sample in samples[:-1])) == len(SAMPLE_PALETTE)
    assert colors[samples[-1]] == colors[samples[0]]
