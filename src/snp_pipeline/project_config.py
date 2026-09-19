"""Where this machine keeps its data.

Two machines run this project: one develops, one analyses. Their reads,
references, region files and results live in different places, and every path
that was written into the source instead of into configuration became a merge
conflict the moment both sides touched it — or worse, a run that read one
machine's layout on the other and failed hours later with a missing file.

So the layout is data, not code. Each machine declares its own in a file that
git does not carry, and the project reads paths from there. There is no
built-in fallback: a missing configuration is an error naming what to do,
because silently defaulting to some layout is exactly how one machine's paths
end up running on another.

What stays in git is identity, not content: `config/intervals.manifest.yaml`
records each region file's checksum and extent, so a commit still says which
regions an experiment measured even though the file itself lives outside.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from snp_pipeline.errors import InputValidationError

CONFIG_ENV_VAR = "SNP_PIPELINE_CONFIG"
DEFAULT_CONFIG_PATH = Path("config/machine.local.yaml")
EXAMPLE_CONFIG_PATH = Path("config/machine.example.yaml")

_PLACEHOLDER = re.compile(r"\$\{(source|data|results)\}")


@dataclass(frozen=True)
class Reference:
    name: str
    fasta: Path
    fai: Path
    repeat_catalog: Path | None

    def inputs(self) -> list[tuple[str, Path]]:
        found = [(f"references.{self.name}.fasta", self.fasta)]
        if self.repeat_catalog is not None:
            found.append((f"references.{self.name}.repeat_catalog", self.repeat_catalog))
        return found


@dataclass(frozen=True)
class Dataset:
    name: str
    reference: str
    samples: dict[str, dict[str, Path]]
    templates: dict[str, str]

    def sample(self, sample_id: str) -> dict[str, Path]:
        try:
            return self.samples[sample_id]
        except KeyError:
            raise InputValidationError(
                f"Dataset {self.name} declares no sample {sample_id}. "
                f"It has: {', '.join(sorted(self.samples)) or '(none)'}.",
                code="MACHINE_CONFIG_SAMPLE_UNKNOWN",
                context={"dataset": self.name, "sample_id": sample_id},
            ) from None

    def template(self, name: str, **fields: object) -> Path:
        try:
            pattern = self.templates[name]
        except KeyError:
            raise InputValidationError(
                f"Dataset {self.name} declares no template {name}. "
                f"It has: {', '.join(sorted(self.templates)) or '(none)'}.",
                code="MACHINE_CONFIG_TEMPLATE_UNKNOWN",
                context={"dataset": self.name, "template": name},
            ) from None
        try:
            return Path(pattern.format(**fields))
        except KeyError as exc:
            raise InputValidationError(
                f"Template {self.name}.{name} needs a field this call did not "
                f"supply: {exc}. The pattern is {pattern!r}.",
                code="MACHINE_CONFIG_TEMPLATE_FIELD_MISSING",
                context={"dataset": self.name, "template": name},
            ) from exc

    def inputs(self) -> list[tuple[str, Path]]:
        return [
            (f"datasets.{self.name}.samples.{sample_id}.{field}", path)
            for sample_id, fields in sorted(self.samples.items())
            for field, path in sorted(fields.items())
        ]


@dataclass(frozen=True)
class MachineConfig:
    """One machine's answer to "where is everything"."""

    path: Path
    machine_id: str
    source_root: Path
    data_root: Path
    results_root: Path
    references: dict[str, Reference]
    datasets: dict[str, Dataset]
    intervals: dict[str, Path]

    def reference(self, name: str) -> Reference:
        try:
            return self.references[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no reference {name}. "
                f"It has: {', '.join(sorted(self.references)) or '(none)'}.",
                code="MACHINE_CONFIG_REFERENCE_UNKNOWN",
                context={"reference": name, "config": str(self.path)},
            ) from None

    def dataset(self, name: str) -> Dataset:
        try:
            return self.datasets[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no dataset {name}. "
                f"It has: {', '.join(sorted(self.datasets)) or '(none)'}.",
                code="MACHINE_CONFIG_DATASET_UNKNOWN",
                context={"dataset": name, "config": str(self.path)},
            ) from None

    def interval(self, name: str) -> Path:
        try:
            return self.intervals[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no interval file {name}. "
                f"It has: {', '.join(sorted(self.intervals)) or '(none)'}.",
                code="MACHINE_CONFIG_INTERVAL_UNKNOWN",
                context={"interval": name, "config": str(self.path)},
            ) from None

    def results(self, *parts: str) -> Path:
        return self.results_root.joinpath(*parts)

    def declared_inputs(self) -> list[tuple[str, Path]]:
        found: list[tuple[str, Path]] = []
        for reference in sorted(self.references.values(), key=lambda r: r.name):
            found.extend(reference.inputs())
        for dataset in sorted(self.datasets.values(), key=lambda d: d.name):
            found.extend(dataset.inputs())
        found.extend((f"intervals.{name}", path) for name, path in sorted(self.intervals.items()))
        return found

    def require_existing(self) -> None:
        """Fail now, naming every absent input, rather than mid-run."""
        missing = [(field, path) for field, path in self.declared_inputs() if not path.exists()]
        if not missing:
            return
        listing = "\n".join(f"  {field}: {path}" for field, path in missing)
        raise InputValidationError(
            f"{self.path} names {len(missing)} input(s) this machine does not "
            f"have:\n{listing}",
            code="MACHINE_CONFIG_INPUT_MISSING",
            context={"config": str(self.path), "missing": [str(p) for _, p in missing]},
        )


def resolve_config_path(project_root: Path | None = None) -> Path:
    """Find this machine's configuration, or say how to make one."""
    import os

    root = project_root or Path.cwd()
    override = os.environ.get(CONFIG_ENV_VAR)
    if override:
        path = Path(override)
        if not path.is_file():
            raise InputValidationError(
                f"{CONFIG_ENV_VAR} points at {path}, which is not a readable file.",
                code="MACHINE_CONFIG_MISSING",
                context={"path": str(path), "source": CONFIG_ENV_VAR},
            )
        return path

    path = root / DEFAULT_CONFIG_PATH
    if path.is_file():
        return path

    raise InputValidationError(
        f"This machine has no data layout configured. Copy "
        f"{EXAMPLE_CONFIG_PATH} to {DEFAULT_CONFIG_PATH} and point it at this "
        f"machine's reads, references and regions, or set {CONFIG_ENV_VAR} to "
        f"a configuration elsewhere. There is deliberately no default: one "
        f"machine's paths do not work on another.",
        code="MACHINE_CONFIG_MISSING",
        context={"expected": str(path), "env_var": CONFIG_ENV_VAR},
    )


def load_machine_config(path: Path | None = None) -> MachineConfig:
    config_path = Path(path) if path is not None else resolve_config_path()
    try:
        raw = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read machine configuration {config_path}: {exc}",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(config_path)},
        ) from exc
    if not isinstance(raw, dict):
        raise InputValidationError(
            f"Machine configuration {config_path} is not a mapping.",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(config_path)},
        )

    roots = raw.get("roots") or {}
    source_root = Path(str(roots.get("source", "source")))
    data_root = Path(str(roots.get("data", "data")))
    results_root = Path(str(roots.get("results", "results")))
    expand = _expander(source_root, data_root, results_root)

    references = {
        name: _reference(name, body, expand)
        for name, body in sorted((raw.get("references") or {}).items())
    }
    datasets = {
        name: _dataset(name, body, expand)
        for name, body in sorted((raw.get("datasets") or {}).items())
    }
    intervals = {
        name: expand(str(value))
        for name, value in sorted((raw.get("intervals") or {}).items())
    }

    return MachineConfig(
        path=config_path,
        machine_id=str((raw.get("machine") or {}).get("id", "unnamed")),
        source_root=source_root,
        data_root=data_root,
        results_root=results_root,
        references=references,
        datasets=datasets,
        intervals=intervals,
    )


def _expander(source: Path, data: Path, results: Path):
    roots = {"source": str(source), "data": str(data), "results": str(results)}

    def expand(value: str) -> Path:
        return Path(_PLACEHOLDER.sub(lambda m: roots[m.group(1)], value))

    return expand


def _reference(name: str, body: object, expand) -> Reference:
    if not isinstance(body, dict) or "fasta" not in body:
        raise InputValidationError(
            f"references.{name} must declare at least `fasta`.",
            code="MACHINE_CONFIG_INVALID",
            context={"reference": name},
        )
    fasta = expand(str(body["fasta"]))
    # The index is not declared separately: two fields for one file are two
    # chances for them to disagree about which reference this is.
    fai = expand(str(body["fai"])) if body.get("fai") else Path(f"{fasta}.fai")
    catalog = expand(str(body["repeat_catalog"])) if body.get("repeat_catalog") else None
    return Reference(name=name, fasta=fasta, fai=fai, repeat_catalog=catalog)


def _dataset(name: str, body: object, expand) -> Dataset:
    if not isinstance(body, dict):
        raise InputValidationError(
            f"datasets.{name} must be a mapping.",
            code="MACHINE_CONFIG_INVALID",
            context={"dataset": name},
        )
    samples = {
        sample_id: {field: expand(str(value)) for field, value in sorted((fields or {}).items())}
        for sample_id, fields in sorted((body.get("samples") or {}).items())
    }
    # Root placeholders are expanded now; the `{sample}`-style fields stay for
    # the call that knows them.
    templates = {
        key: str(expand(str(value)))
        for key, value in sorted((body.get("templates") or {}).items())
    }
    return Dataset(
        name=name,
        reference=str(body.get("reference", "")),
        samples=samples,
        templates=templates,
    )


INTERVALS_MANIFEST_PATH = Path("config/intervals.manifest.yaml")


def verify_intervals(
    intervals: dict[str, Path], *, manifest_path: Path | None = None
) -> None:
    """Check that each pinned region file is still the one that was pinned.

    Only names present in the manifest are checked: a machine may point at
    region files this project has not pinned, and that is not an error. What is
    an error is a pinned name whose content has changed, because then a run
    over it is not comparable to the runs that came before, and nothing else
    would say so.
    """
    import hashlib

    path = manifest_path or INTERVALS_MANIFEST_PATH
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read interval manifest {path}: {exc}",
            code="INTERVAL_MANIFEST_INVALID",
            context={"path": str(path)},
        ) from exc

    pinned = raw.get("intervals") or {}
    mismatches: list[str] = []
    for name, declared in sorted(pinned.items()):
        location = intervals.get(name)
        if location is None or not location.is_file():
            continue
        digest = hashlib.sha256(location.read_bytes()).hexdigest()
        expected = str(declared.get("sha256", ""))
        if digest != expected:
            mismatches.append(
                f"  {name}: {location}\n    expected {expected}\n    found    {digest}"
            )

    if mismatches:
        listing = "\n".join(mismatches)
        raise InputValidationError(
            "Region files no longer match what this project pinned:\n"
            f"{listing}\n"
            "A changed region file is a different experiment. Update "
            f"{path} in the same commit as whatever regenerated it.",
            code="INTERVAL_CHECKSUM_MISMATCH",
            context={"manifest": str(path), "count": len(mismatches)},
        )


def main(argv: list[str] | None = None) -> int:
    """`--check` validates this machine's configuration and says what is wrong."""
    import argparse

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--check", action="store_true", help="validate and report")
    args = parser.parse_args(argv)

    config = load_machine_config(args.config)
    print(f"machine:   {config.machine_id}")
    print(f"config:    {config.path}")
    print(f"roots:     source={config.source_root} data={config.data_root} results={config.results_root}")
    print(f"references: {', '.join(sorted(config.references)) or '(none)'}")
    print(f"datasets:   {', '.join(sorted(config.datasets)) or '(none)'}")
    print(f"intervals:  {', '.join(sorted(config.intervals)) or '(none)'}")
    if args.check:
        config.require_existing()
        verify_intervals(config.intervals)
        print(f"OK: {len(config.declared_inputs())} declared inputs present, regions match")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


_CACHED: MachineConfig | None = None


def current() -> MachineConfig:
    """This process's machine configuration, loaded once.

    Module-level defaults are evaluated at import, long before any CLI has
    parsed `--config`, so they cannot take a configuration as an argument. They
    ask for it here instead, and the answer is cached because a default that
    re-reads a file every time it is referenced is a default nobody will use.
    """
    global _CACHED
    if _CACHED is None:
        _CACHED = load_machine_config()
    return _CACHED


def reset_cache() -> None:
    """Forget the loaded configuration. For tests, and for a CLI that has just
    been handed a different `--config` than the one a default already read."""
    global _CACHED
    _CACHED = None


def use(config: MachineConfig) -> None:
    """Adopt an already-loaded configuration as this process's own."""
    global _CACHED
    _CACHED = config


def results_root(*parts: str) -> Path:
    return current().results(*parts)
