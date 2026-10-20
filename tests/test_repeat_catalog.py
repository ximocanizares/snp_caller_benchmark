"""The repeat catalog pvc reads: where it is, its reference view, its build and record."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest

from conftest import FAKE_CONTAINER, FakePodman
from snp_pipeline import dev_container, repeat_catalog
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.pop_var_caller_cli import sha256_of
from snp_pipeline.repeat_catalog import (
    adopt_catalog,
    build_catalog,
    catalog_identity,
    catalog_path,
    make_reference_view,
    reference_view_path,
    require_catalog,
    require_reference_view,
)

PVC = "/opt/pop_var_caller/target/release/pvc"


def test_without_a_declared_catalog_it_is_pvc_s_default_beside_the_fasta(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"

    assert catalog_path(fasta, None) == tmp_path / "ref.fa.repeats.parquet"
    assert catalog_path(fasta, tmp_path / "c" / "x.repeats.parquet") == (
        tmp_path / "c" / "x.repeats.parquet"
    )


def test_a_missing_catalog_is_refused_naming_the_build(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        require_catalog(tmp_path / "ref.fa.repeats.parquet", reference_name="ref_x")

    assert raised.value.code == "POP_VAR_CALLER_CATALOG_MISSING"
    assert "snp_pipeline.repeat_catalog --reference ref_x" in str(raised.value)


def test_type_regions_is_given_the_fasta_or_the_link_named_after_the_catalog(
    tmp_path: Path,
) -> None:
    fasta = tmp_path / "src" / "ref.fa"

    assert reference_view_path(Path(f"{fasta}.repeats.parquet"), fasta) == fasta
    assert reference_view_path(tmp_path / "data" / "ref.fa.repeats.parquet", fasta) == (
        tmp_path / "data" / "ref.fa"
    )
    with pytest.raises(InputValidationError) as raised:
        reference_view_path(tmp_path / "data" / "catalog.parquet", fasta)
    assert raised.value.code == "REPEAT_CATALOG_NAME_INVALID"


def _reference(root: Path) -> tuple[Path, Path]:
    fasta = root / "src" / "ref.fa"
    fasta.parent.mkdir(parents=True)
    fasta.write_text(">ctgA\nACGT\n", encoding="ascii")
    fai = Path(f"{fasta}.fai")
    fai.write_text("ctgA\t4\t6\t4\t5\n", encoding="ascii")
    return fasta, fai


def test_the_reference_view_links_the_fasta_and_its_index_beside_the_catalog(
    tmp_path: Path,
) -> None:
    fasta, fai = _reference(tmp_path)
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("catalog\n", encoding="ascii")

    view = make_reference_view(catalog, fasta=fasta, fai=fai, workspace=tmp_path, force=False)

    assert view == tmp_path / "data" / "catalogs" / "ref.fa"
    # Relative inside the workspace, so /workspace/... reaches them in the container.
    assert os.readlink(view) == "../../src/ref.fa"
    assert os.readlink(f"{view}.fai") == "../../src/ref.fa.fai"
    assert require_reference_view(catalog, fasta=fasta, fai=fai) == view
    # Made again, nothing changes.
    assert make_reference_view(catalog, fasta=fasta, fai=fai, workspace=tmp_path, force=False) == view


def test_a_fasta_outside_the_workspace_is_linked_by_its_real_path(tmp_path: Path) -> None:
    """A data disk the container mounts at its own path is reached the same way."""
    fasta, fai = _reference(tmp_path / "disk")
    workspace = tmp_path / "study"
    catalog = workspace / "data" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("catalog\n", encoding="ascii")

    view = make_reference_view(catalog, fasta=fasta, fai=fai, workspace=workspace, force=False)

    assert os.readlink(view) == os.path.realpath(fasta)


def test_a_view_that_is_another_file_is_refused_and_a_link_replaced_only_by_force(
    tmp_path: Path,
) -> None:
    fasta, fai = _reference(tmp_path)
    catalog = tmp_path / "data" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("catalog\n", encoding="ascii")
    other = tmp_path / "other.fa"
    other.write_text(">x\nA\n", encoding="ascii")
    (tmp_path / "data" / "ref.fa").symlink_to(other)

    with pytest.raises(InputValidationError) as raised:
        require_reference_view(catalog, fasta=fasta, fai=fai)
    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_VIEW_INVALID"
    with pytest.raises(InputValidationError) as raised:
        make_reference_view(catalog, fasta=fasta, fai=fai, workspace=tmp_path, force=False)
    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_VIEW_EXISTS"

    make_reference_view(catalog, fasta=fasta, fai=fai, workspace=tmp_path, force=True)
    assert require_reference_view(catalog, fasta=fasta, fai=fai) == tmp_path / "data" / "ref.fa"


class _Pvc:
    """pvc in the container, as podman runs it: repeat-catalog writes --output
    and its log beside it, refusing (as pvc does, 04077a95) a log already there
    without --force; type-regions verifies (or, with ``refuse``, refuses) the
    catalog it reads."""

    def __init__(self, podman: FakePodman, workspace: Path) -> None:
        self.podman = podman
        self.workspace = workspace
        self.builds: list[list[str]] = []
        self.verifications: list[list[str]] = []
        self.refuse: str | None = None
        self.during_build = None

    def host(self, container_path: str) -> Path:
        return self.workspace / container_path.removeprefix("/workspace/")

    def __call__(self, command, *, what, timeout=None):
        command = list(command)
        if "repeat-catalog" in command:
            self.builds.append(command)
            output = command[command.index("--output") + 1]
            log = Path(f"{self.host(output)}.log")
            if log.exists() and "--force" not in command:
                raise InputValidationError(
                    f"Unable to {what}: a log is already at {log}; pass --force",
                    code="DEVELOPMENT_CONTAINER_UNAVAILABLE",
                )
            self.host(output).write_text(f"catalog {len(self.builds)}\n", encoding="ascii")
            log.write_text(f"log of build {len(self.builds)}\n", encoding="ascii")
            if self.during_build is not None:
                self.during_build()
            return "period_6\t0\n"
        if "type-regions" in command:
            self.verifications.append(command)
            # It reads <reference>.repeats.parquet beside the view it is handed.
            reference = self.host(command[command.index("--reference") + 1])
            assert Path(f"{reference}.repeats.parquet").is_file()
            assert Path(f"{reference}.fai").exists()
            assert self.host(command[command.index("--regions") + 1]).read_text() == "ctgA\t0\t1\n"
            if self.refuse is not None:
                raise InputValidationError(f"Unable to {what}: {self.refuse}",
                                           code="DEVELOPMENT_CONTAINER_UNAVAILABLE")
            self.host(command[command.index("--output") + 1]).write_text("## tool\n")
            return ""
        return self.podman(command, what=what, timeout=timeout)


def _build(tmp_path: Path, monkeypatch, fake_podman: FakePodman, **options):
    fasta, fai = _reference(tmp_path)
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    pvc = _Pvc(fake_podman, tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", pvc)
    record = build_catalog(
        reference_name="ref_x",
        fasta=fasta,
        fai=fai,
        catalog=catalog,
        workspace=tmp_path,
        threads=options.pop("threads", 2),
        force=options.pop("force", False),
    )
    return record, catalog, pvc


def test_a_build_runs_pvc_in_the_container_and_records_what_built_it(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    record, catalog, pvc = _build(tmp_path, monkeypatch, fake_podman)

    assert pvc.builds == [
        [
            "podman", "exec", "--workdir", "/workspace", FAKE_CONTAINER, PVC,
            "repeat-catalog",
            "--reference", "/workspace/src/ref.fa",
            "--output", "/workspace/data/catalogs/ref.fa.repeats.parquet",
            "--threads", "2",
        ]
    ]
    written = json.loads(Path(f"{catalog}.build.json").read_text(encoding="utf-8"))
    assert written["schema_version"] == "pvc-repeat-catalog-build-v1"
    assert written["sha256"] == sha256_of(catalog)
    assert written["reference"] == "ref_x"
    assert written["caller"]["caller_binary_sha256"] == sha256_of(fake_podman.binary)
    assert written["reference_view"] == str(tmp_path / "data" / "catalogs" / "ref.fa")
    log = Path(f"{catalog}.log")
    assert written["log"] == {"path": str(log), "sha256": sha256_of(log)}
    assert record["reused"] is False
    assert catalog_identity(catalog)["build_record"]["matches"] is True


def test_a_failed_build_s_log_does_not_block_the_next_build(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    """pvc writes <catalog>.log and will not write over one without --force: a
    log beside a catalog that is not there is a failed or removed build's, and
    is removed before building, not handed to pvc to refuse."""
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    Path(f"{catalog}.log").write_text("an earlier build's log\n", encoding="ascii")

    record, catalog, pvc = _build(tmp_path, monkeypatch, fake_podman)

    assert "--force" not in pvc.builds[0]
    assert Path(f"{catalog}.log").read_text(encoding="ascii") == "log of build 1\n"
    assert record["log"]["sha256"] == sha256_of(Path(f"{catalog}.log"))


def test_a_recorded_catalog_is_reused_and_an_unrecorded_one_refused(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    _, catalog, pvc = _build(tmp_path, monkeypatch, fake_podman)

    again = build_catalog(
        reference_name="ref_x",
        fasta=tmp_path / "src" / "ref.fa",
        fai=tmp_path / "src" / "ref.fa.fai",
        catalog=catalog,
        workspace=tmp_path,
        threads=2,
        force=False,
    )
    assert again["reused"] is True
    assert len(pvc.builds) == 1

    catalog.write_text("edited by hand\n", encoding="ascii")
    with pytest.raises(InputValidationError) as raised:
        build_catalog(
            reference_name="ref_x",
            fasta=tmp_path / "src" / "ref.fa",
            fai=tmp_path / "src" / "ref.fa.fai",
            catalog=catalog,
            workspace=tmp_path,
            threads=2,
            force=False,
        )
    assert raised.value.code == "REPEAT_CATALOG_UNRECORDED"
    assert catalog_identity(catalog)["build_record"]["matches"] is False

    rebuilt = build_catalog(
        reference_name="ref_x",
        fasta=tmp_path / "src" / "ref.fa",
        fai=tmp_path / "src" / "ref.fa.fai",
        catalog=catalog,
        workspace=tmp_path,
        threads=2,
        force=True,
    )
    assert pvc.builds[-1][-1] == "--force"
    assert rebuilt["sha256"] == sha256_of(catalog)


def test_a_catalog_outside_the_workspace_is_refused_before_pvc_runs(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    fasta, fai = _reference(tmp_path)
    pvc = _Pvc(fake_podman, tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", pvc)

    with pytest.raises(InputValidationError) as raised:
        build_catalog(
            reference_name="ref_x",
            fasta=fasta,
            fai=fai,
            catalog=tmp_path.parent / "elsewhere.repeats.parquet",
            workspace=tmp_path,
            threads=1,
            force=False,
        )

    assert raised.value.code == "PATH_OUTSIDE_CONTAINER_WORKSPACE"
    assert pvc.builds == []


def test_the_command_line_builds_the_machine_configuration_s_catalog(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman, capsys
) -> None:
    _reference(tmp_path)
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: fixture\nroots:\n  source: src\n  data: data\n  results: out\n"
        "references:\n  ref_x:\n    fasta: ${source}/ref.fa\n"
        "    repeat_catalog: ${data}/catalogs/ref.fa.repeats.parquet\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(machine))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", _Pvc(fake_podman, tmp_path))

    assert repeat_catalog.main(["--reference", "ref_x"]) == 0

    out = capsys.readouterr().out
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    assert f"sha256 {sha256_of(catalog)}" in out
    assert "reference view for pvc dev type-regions" in out


def _rebuild(tmp_path: Path, catalog: Path, **options):
    return build_catalog(
        reference_name="ref_x",
        fasta=options.pop("fasta", tmp_path / "src" / "ref.fa"),
        fai=options.pop("fai", tmp_path / "src" / "ref.fa.fai"),
        catalog=catalog,
        workspace=tmp_path,
        threads=options.pop("threads", 2),
        force=options.pop("force", False),
        **options,
    )


def test_a_pvc_rebuilt_during_the_build_leaves_no_record(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    fasta, fai = _reference(tmp_path)
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    pvc = _Pvc(fake_podman, tmp_path)
    pvc.during_build = fake_podman.rebuild
    monkeypatch.setattr(dev_container, "run_podman", pvc)

    with pytest.raises(PipelineError) as raised:
        _rebuild(tmp_path, catalog)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    assert not Path(f"{catalog}.build.json").exists()


def test_a_catalog_with_no_record_is_refused_unless_forced(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    _reference(tmp_path)
    catalog = tmp_path / "data" / "catalogs" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("built by hand\n", encoding="ascii")
    pvc = _Pvc(fake_podman, tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", pvc)

    with pytest.raises(InputValidationError) as raised:
        _rebuild(tmp_path, catalog)

    assert raised.value.code == "REPEAT_CATALOG_UNRECORDED"
    assert "--adopt" in str(raised.value)
    assert pvc.builds == []
    assert catalog.read_text() == "built by hand\n"


def test_a_recorded_catalog_is_not_reused_for_another_reference(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    _, catalog, pvc = _build(tmp_path, monkeypatch, fake_podman)
    other = tmp_path / "src" / "other.fa"
    other.write_text(">ctgA\nACGT\n", encoding="ascii")

    with pytest.raises(InputValidationError) as raised:
        _rebuild(tmp_path, catalog, fasta=other)

    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_MISMATCH"
    assert len(pvc.builds) == 1


def test_an_unreadable_record_is_refused_and_replaced_with_force(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    _, catalog, pvc = _build(tmp_path, monkeypatch, fake_podman)
    record = Path(f"{catalog}.build.json")

    for corrupt in ("{not json", json.dumps({"schema_version": "another-v9"})):
        record.write_text(corrupt, encoding="utf-8")
        with pytest.raises(InputValidationError) as raised:
            _rebuild(tmp_path, catalog)
        assert raised.value.code == "REPEAT_CATALOG_RECORD_INVALID"

    rebuilt = _rebuild(tmp_path, catalog, force=True)

    assert rebuilt["reused"] is False
    assert json.loads(record.read_text())["sha256"] == sha256_of(catalog)
    assert not Path(f"{record}.tmp").exists()
    assert len(pvc.builds) == 2


def test_a_reference_without_its_files_or_threads_is_refused(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog = tmp_path / "data" / "ref.fa.repeats.parquet"
    monkeypatch.setattr(dev_container, "run_podman", _Pvc(fake_podman, tmp_path))
    with pytest.raises(InputValidationError) as raised:
        _rebuild(tmp_path, catalog)
    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_MISSING"

    _reference(tmp_path)
    with pytest.raises(InputValidationError) as raised:
        _rebuild(tmp_path, catalog, threads=0)
    assert raised.value.code == "REPEAT_CATALOG_THREADS_INVALID"


@pytest.mark.parametrize("beside_the_fasta", [True, False])
def test_a_catalog_under_the_sources_is_refused(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman, beside_the_fasta: bool
) -> None:
    """The sources are read-only: neither the catalog nor its view goes there."""
    fasta, _ = _reference(tmp_path)
    catalog = (
        Path(f"{fasta}.repeats.parquet")
        if beside_the_fasta
        else tmp_path / "src" / "catalogs" / "ref.fa.repeats.parquet"
    )
    pvc = _Pvc(fake_podman, tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", pvc)

    for build in (_rebuild, None):
        with pytest.raises(InputValidationError) as raised:
            if build is not None:
                build(tmp_path, catalog, source_root=Path("src"))
            else:
                catalog.parent.mkdir(parents=True, exist_ok=True)
                catalog.write_text("built by hand\n", encoding="ascii")
                _adopt(tmp_path, catalog, source_root=Path("src"))
        assert raised.value.code == "REPEAT_CATALOG_UNDER_SOURCE"
    assert pvc.builds == [] and pvc.verifications == []


def test_the_command_line_refuses_to_build_under_the_machine_s_sources(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman, capsys
) -> None:
    _reference(tmp_path)
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: fixture\nroots:\n  source: src\n  data: data\n  results: out\n"
        "references:\n  ref_x:\n    fasta: ${source}/ref.fa\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(machine))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", _Pvc(fake_podman, tmp_path))

    assert repeat_catalog.main(["--reference", "ref_x"]) != 0

    assert "REPEAT_CATALOG_UNDER_SOURCE" in capsys.readouterr().err
    assert not (tmp_path / "src" / "ref.fa.repeats.parquet").exists()


# -- adopting a catalog built elsewhere -------------------------------------------


def _adopt(tmp_path: Path, catalog: Path, **options):
    return adopt_catalog(
        reference_name="ref_x",
        fasta=tmp_path / "src" / "ref.fa",
        fai=tmp_path / "src" / "ref.fa.fai",
        catalog=catalog,
        workspace=tmp_path,
        force=options.pop("force", False),
        **options,
    )


def write_catalog(path: Path, contigs: list[tuple[str, int, str]], reference_md5: str) -> Path:
    """A Parquet file with the header pvc repeat-catalog writes in its footer."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    header = "format\t2\ntool_version\t0.1.0\n" f"reference_md5\t{reference_md5}\n" + "".join(
        f"contig\t{name}\t{length}\t{md5}\t6\t4\t5\t0\n" for name, length, md5 in contigs
    )
    table = pa.table({"contig": pa.array([], pa.uint32())}).replace_schema_metadata(
        {b"ng_repeat_catalog": header.encode()}
    )
    pq.write_table(table, path)
    return path


ACGT_MD5 = hashlib.md5(b"ACGT").hexdigest()


def _hand_built(tmp_path: Path, monkeypatch, fake_podman: FakePodman) -> tuple[Path, _Pvc]:
    _reference(tmp_path)
    catalog = tmp_path / "data" / "pvc" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)
    write_catalog(catalog, [("ctgA", 4, ACGT_MD5)], ACGT_MD5)
    pvc = _Pvc(fake_podman, tmp_path)
    monkeypatch.setattr(dev_container, "run_podman", pvc)
    return catalog, pvc


def test_a_catalog_is_adopted_once_pvc_has_verified_it(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    before = catalog.read_bytes()

    record = _adopt(tmp_path, catalog)

    view = tmp_path / "data" / "pvc" / "ref.fa"
    [verification] = pvc.verifications
    assert verification[-8:] == [
        "dev",
        "type-regions",
        "--reference", "/workspace/data/pvc/ref.fa",
        "--regions", verification[-3],
        "--output", verification[-1],
    ]
    assert pvc.builds == []
    assert catalog.read_bytes() == before
    written = json.loads(Path(f"{catalog}.build.json").read_text(encoding="utf-8"))
    assert written["origin"] == "adopted"
    assert written["sha256"] == sha256_of(catalog)
    assert written["caller"] is None
    assert written["verification"]["caller"]["caller_binary_sha256"] == sha256_of(
        fake_podman.binary
    )
    assert written["verification"]["digests"]["contigs_compared"] == 1
    assert written["verification"]["digests"]["catalog_header"]["tool_version"] == "0.1.0"
    assert written["reference_view"] == str(view)
    assert record["reused"] is False
    assert require_reference_view(catalog, fasta=tmp_path / "src" / "ref.fa",
                                  fai=tmp_path / "src" / "ref.fa.fai") == view
    # Its scratch is gone; only the record and the view were written.
    assert sorted(path.name for path in catalog.parent.iterdir()) == [
        "ref.fa", "ref.fa.fai", "ref.fa.repeats.parquet", "ref.fa.repeats.parquet.build.json",
    ]
    identity = catalog_identity(catalog)["build_record"]
    assert identity["matches"] is True and identity["origin"] == "adopted"

    # Adopted, it is reused, by adoption or by a build, and pvc builds nothing.
    assert _adopt(tmp_path, catalog)["reused"] is True
    assert _rebuild(tmp_path, catalog)["reused"] is True
    assert pvc.builds == [] and len(pvc.verifications) == 1


@pytest.mark.parametrize(
    ("contigs", "reference_md5"),
    [
        ([("ctgA", 4, hashlib.md5(b"ACGA").hexdigest())], ACGT_MD5),
        ([("ctgA", 5, ACGT_MD5)], ACGT_MD5),
        ([("ctgB", 4, ACGT_MD5)], ACGT_MD5),
        ([("ctgA", 4, ACGT_MD5), ("ctgB", 4, ACGT_MD5)], ACGT_MD5),
        ([("ctgA", 4, ACGT_MD5)], "0" * 32),
    ],
)
def test_a_catalog_of_other_bases_is_refused_before_pvc_runs(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman, contigs, reference_md5
) -> None:
    """pvc dev type-regions reads only the .fai, so it would take a catalog of other
    bases with the same contigs: the toolkit compares the digests itself."""
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    write_catalog(catalog, contigs, reference_md5)

    with pytest.raises(InputValidationError) as raised:
        _adopt(tmp_path, catalog)

    assert raised.value.code == "REPEAT_CATALOG_ADOPT_REFUSED"
    assert pvc.verifications == []
    assert sorted(path.name for path in catalog.parent.iterdir()) == ["ref.fa.repeats.parquet"]


def test_a_file_that_is_not_a_pvc_catalog_is_refused(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    for content in (b"not parquet\n", None):
        if content is None:
            import pyarrow as pa
            import pyarrow.parquet as pq

            pq.write_table(pa.table({"x": [1]}), catalog)
        else:
            catalog.write_bytes(content)
        with pytest.raises(InputValidationError) as raised:
            _adopt(tmp_path, catalog)
        assert raised.value.code == "REPEAT_CATALOG_HEADER_UNREADABLE"
    assert pvc.verifications == []


def test_a_catalog_pvc_refuses_is_not_adopted_and_leaves_no_view(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    pvc.refuse = "the catalog is not this reference's: contig ctgA has another MD5"

    with pytest.raises(InputValidationError) as raised:
        _adopt(tmp_path, catalog)

    assert raised.value.code == "REPEAT_CATALOG_ADOPT_REFUSED"
    assert "another MD5" in str(raised.value)
    assert sorted(path.name for path in catalog.parent.iterdir()) == ["ref.fa.repeats.parquet"]


def test_a_pvc_rebuilt_while_it_verified_records_nothing(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    real = pvc.__call__

    def rebuild_while_verifying(command, *, what, timeout=None):
        out = real(command, what=what, timeout=timeout)
        if "type-regions" in command:
            fake_podman.rebuild()
        return out

    monkeypatch.setattr(dev_container, "run_podman", rebuild_while_verifying)

    with pytest.raises(PipelineError) as raised:
        _adopt(tmp_path, catalog)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    assert not Path(f"{catalog}.build.json").exists()


def test_adopting_needs_a_catalog_and_a_record_for_another_file_needs_force(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    with pytest.raises(InputValidationError) as raised:
        _adopt(tmp_path, tmp_path / "data" / "pvc" / "absent.fa.repeats.parquet")
    assert raised.value.code == "POP_VAR_CALLER_CATALOG_MISSING"

    _adopt(tmp_path, catalog)
    # The record names another file than the catalog now is.
    record = Path(f"{catalog}.build.json")
    stale = json.loads(record.read_text())
    stale["sha256"] = "0" * 64
    record.write_text(json.dumps(stale))
    with pytest.raises(InputValidationError) as raised:
        _adopt(tmp_path, catalog)
    assert raised.value.code == "REPEAT_CATALOG_UNRECORDED"

    assert _adopt(tmp_path, catalog, force=True)["sha256"] == sha256_of(catalog)
    assert len(pvc.verifications) == 2


def test_the_command_line_adopts_the_machine_configuration_s_catalog(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman, capsys
) -> None:
    catalog, pvc = _hand_built(tmp_path, monkeypatch, fake_podman)
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: fixture\nroots:\n  source: src\n  data: data\n  results: out\n"
        "references:\n  ref_x:\n    fasta: ${source}/ref.fa\n"
        "    repeat_catalog: ${data}/pvc/ref.fa.repeats.parquet\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(machine))
    monkeypatch.chdir(tmp_path)

    assert repeat_catalog.main(["--reference", "ref_x", "--adopt"]) == 0

    assert "adopted, its digests and pvc dev type-regions verified" in capsys.readouterr().out
    assert pvc.builds == [] and len(pvc.verifications) == 1
    assert json.loads(Path(f"{catalog}.build.json").read_text())["origin"] == "adopted"


# -- with the real binary (SNP_PIPELINE_TEST_PVC, or pvc on PATH) ---------------------

FIXTURE = Path(__file__).parent / "fixtures" / "pvc_type_regions"


def _real_pvc() -> Path:
    import shutil

    named = os.environ.get("SNP_PIPELINE_TEST_PVC")
    found = Path(named) if named else (Path(p) if (p := shutil.which("pvc")) else None)
    if found is None or not found.is_file():
        pytest.skip("no pvc binary (set SNP_PIPELINE_TEST_PVC to one, or put pvc on PATH)")
    return found


def test_the_real_pvc_verifies_an_adopted_catalog_and_refuses_another_reference_s(
    tmp_path: Path, monkeypatch, fake_podman: FakePodman
) -> None:
    """type-regions opens the catalog against the reference's digests: the
    catalog of the reference is adopted, one built on another sequence with the
    same contigs is refused."""
    import shutil
    import subprocess

    pvc = _real_pvc()
    source = tmp_path / "src"
    source.mkdir()
    for name in ("ref.fa", "ref.fa.fai"):
        shutil.copyfile(FIXTURE / name, source / name)
    other = tmp_path / "other"
    other.mkdir()
    text = (FIXTURE / "ref.fa").read_text(encoding="ascii")
    first = text.index("\n") + 1
    swapped = {"A": "C", "C": "G", "G": "T", "T": "A"}[text[first]]
    (other / "ref.fa").write_text(text[:first] + swapped + text[first + 1 :], encoding="ascii")
    shutil.copyfile(FIXTURE / "ref.fa.fai", other / "ref.fa.fai")
    catalog = tmp_path / "data" / "pvc" / "ref.fa.repeats.parquet"
    catalog.parent.mkdir(parents=True)

    def in_the_container(command, *, what, timeout=None):
        if "type-regions" not in command:
            return fake_podman(command, what=what, timeout=timeout)
        argv = [str(pvc)] + [
            argument.replace("/workspace", str(tmp_path))
            for argument in command[command.index("type-regions") - 1 :]
        ]
        ran = subprocess.run(argv, capture_output=True, text=True, timeout=120)
        if ran.returncode != 0:
            raise InputValidationError(
                f"Unable to {what}: {ran.stderr}", code="DEVELOPMENT_CONTAINER_UNAVAILABLE"
            )
        return ran.stdout

    monkeypatch.setattr(dev_container, "run_podman", in_the_container)

    def build_for(fasta: Path) -> None:
        # pvc refuses to write over the earlier build's log without --force.
        catalog.unlink(missing_ok=True)
        Path(f"{catalog}.log").unlink(missing_ok=True)
        subprocess.run(
            [str(pvc), "repeat-catalog", "--reference", str(fasta), "--output", str(catalog)],
            check=True, capture_output=True, timeout=120,
        )

    build_for(other / "ref.fa")
    with pytest.raises(InputValidationError) as raised:
        _adopt(tmp_path, catalog)
    assert raised.value.code == "REPEAT_CATALOG_ADOPT_REFUSED"
    assert not Path(f"{catalog}.build.json").exists()

    build_for(source / "ref.fa")
    record = _adopt(tmp_path, catalog)
    assert record["origin"] == "adopted" and record["sha256"] == sha256_of(catalog)
