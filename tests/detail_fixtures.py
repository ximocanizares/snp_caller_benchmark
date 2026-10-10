"""Draw sets of detail regions for tests, built with the toolkit's own sampler.

`build_draw_set` draws tiles of a synthetic frame with
`region_sampling.sample_grid` -- what ``build_region_sample.py grid`` runs --
optionally with sampling strata and boosters, and writes every file and the
draw set itself as the command would. The strata come from a synthetic
stratification release declared in a machine configuration of the sampler's
own, written beside the draw set: the study machine never needs to know it.
Nothing here names a genome, a sample or a release.
"""

from __future__ import annotations

import gzip
from collections.abc import Mapping, Sequence
from pathlib import Path

import yaml

from snp_pipeline.benchmark import region_sampling as rs
from snp_pipeline.benchmark.stratification_set import pin_stratification_set
from snp_pipeline.project_config import load_machine_config


def write_text(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def write_strata_set(
    root: Path,
    beds: Mapping[str, str],
    sampling: Mapping[str, Mapping[str, int]],
    *,
    samples: Sequence[str],
) -> tuple[Path, object]:
    """A synthetic release of ``beds`` (stratum id to BED text), a machine
    configuration declaring it, and a pinned ``stratification-set-v2`` with
    ``sampling``; return the set's path and that machine."""
    release = root / "strata_release"
    rows = []
    for stratum_id, text in beds.items():
        relative = f"Repeats/{stratum_id}.bed.gz"
        path = release / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))
        rows.append(f"{stratum_id}\t{relative}\n")
    write_text(release / "index.tsv", "".join(rows))
    machine_path = write_text(
        root / "sampler_machine.yaml",
        "machine:\n  id: sampler\n"
        f"roots:\n  source: {root}\n  data: {root}\n  results: {root / 'sampler_results'}\n"
        "references: {}\n"
        "stratification_sources:\n  synthetic_release:\n"
        f"    index: {release / 'index.tsv'}\n",
    )
    set_path = write_text(
        root / "strata" / "synthetic_strata.yaml",
        yaml.safe_dump(
            {
                "schema_version": "stratification-set-v2",
                "name": "synthetic_strata",
                "source": "synthetic_release",
                "common": [{"directory": "Repeats"}],
                "samples": {sample: [] for sample in samples},
                "pins": "synthetic_strata.pins.tsv",
                "sampling": dict(sampling),
            },
            sort_keys=False,
        ),
    )
    machine = load_machine_config(machine_path)
    pin_stratification_set(set_path, machine)
    return set_path, machine


def build_draw_set(
    draw_set: Path,
    *,
    fai: Path,
    frame_bed: Path,
    output_dir: Path,
    window_bp: int,
    seeds: Sequence[int],
    count: int,
    contigs: Sequence[str],
    strata: tuple[Path, object] | None = None,
    cells_per_draw: Mapping[str, int] | None = None,
) -> rs.DrawSet:
    """Draw and write a draw set (``<name>.yaml``) as the sampler's ``grid``
    command does; return it, loaded."""
    arguments: dict[str, object] = {
        "fai": fai,
        "window_bp": window_bp,
        "frame_beds": [frame_bed],
        "seeds": list(seeds),
        "count": count,
        "tiles_template": f"{draw_set.stem}.tiles.seed{{seed}}.n{{n}}",
        "output_dir": output_dir,
        "draw_set": draw_set,
        "contigs": list(contigs),
    }
    if strata is not None:
        set_path, machine = strata
        arguments.update(
            strata_set=set_path,
            cells_per_draw=dict(cells_per_draw or {}),
            cells_template=f"{draw_set.stem}.cells.seed{{seed}}.{{stratum}}.n{{n}}",
            machine=machine,
        )
    result = rs.sample_grid(**arguments)
    rs.write_outputs(result.files(), force=False)
    return rs.load_draw_set(draw_set)


def repin(draw_set: Path, edit) -> None:
    """Rewrite a draw set's record through ``edit(record)``, as a hand edit
    that also updated a checksum would."""
    record = yaml.safe_load(draw_set.read_text(encoding="utf-8"))
    edit(record)
    draw_set.write_text(yaml.safe_dump(record, sort_keys=False), encoding="utf-8")
