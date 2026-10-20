"""The generic sweep executor: a study's plan of caller runs, run the way it has to be.

A study's launcher writes the plan -- one row per run: caller, sample, manifest,
output directory, log -- and `snp_pipeline.caller_sweep` runs it: the three
container callers through `podman exec` with the development image measured on
the host, DeepVariant on the host, every input validated before any run starts,
a failure carried past, and, with --resume, a finished run skipped and a broken
one cleared and retried once no live caller run is writing it.

podman and the host interpreter are stubs that record what they were asked and
play the part of a caller: they write exit_status.json into the output
directory they are handed. Nothing here needs data, a container or a caller;
it passes on an empty tree, inside a temporary study.
"""

from __future__ import annotations

import fcntl
import json
import os
import shlex
import sys
from pathlib import Path

import pytest

from snp_pipeline import caller_sweep
from snp_pipeline.caller_slots import (
    acquire_slot,
    reservation_files,
    reserve_whole_caller_budget,
)

TOOLKIT = Path(__file__).resolve().parents[1]
IMAGE = "localhost/snp-pipeline:test"
CALLER_IMAGE = "docker.io/google/deepvariant:test"
CONTAINER = "sweep-test-dev"
CONTAINER_PYTHON = "/opt/venv/bin/python"

STUB = """#!{python}
import json, os, sys

program = os.path.basename(sys.argv[0])
args = sys.argv[1:]


def record(kind):
    try:
        stdout = os.readlink("/proc/self/fd/1")
    except OSError:
        stdout = None
    with open(os.environ["STUB_RECORD"], "a", encoding="utf-8") as handle:
        handle.write(json.dumps(
            {{"program": program, "kind": kind, "args": args, "stdout": stdout}}) + "\\n")


def play_caller(arguments):
    output_dir = arguments[arguments.index("--output-dir") + 1]
    record("run_caller")
    print("caller output for", output_dir)
    failing = [item for item in os.environ.get("STUB_FAIL", "").split(",") if item]
    status = 3 if output_dir in failing else 0
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, "exit_status.json"), "w", encoding="utf-8") as handle:
        json.dump({{"success": status == 0}}, handle)
    sys.exit(status)


if program == "podman":
    if args[:2] == ["image", "inspect"]:
        if args[2] in os.environ.get("STUB_MISSING_IMAGES", "").split(","):
            sys.exit(125)
        print(f"sha256:id-of-{{args[2]}} sha256:digest-of-{{args[2]}}")
    elif args[:2] == ["container", "exists"]:
        sys.exit(1 if os.environ.get("STUB_NO_CONTAINER") else 0)
    elif args[:1] == ["inspect"] and "{{{{.State.Running}}}}" in args:
        print(os.environ.get("STUB_RUNNING", "true"))
    elif args[:1] == ["inspect"]:
        print(os.environ["STUB_WORKSPACE"])
    elif args[:1] == ["exec"]:
        tail = args[args.index("-m") + 1:]
        if tail[0] == "snp_pipeline.toolkit_scripts":
            record("toolkit_scripts")
            sys.exit(0)
        play_caller(tail)
    else:
        sys.exit(64)
else:
    if args[:2] == ["-m", "snp_pipeline.toolkit_scripts"]:
        record("toolkit_scripts")
        sys.exit(0)
    if args[:2] == ["-m", "snp_pipeline.run_caller"]:
        play_caller(args[2:])
    sys.exit(64)
"""

INPUTS = {
    "reference_fasta": "ref/genome.fa",
    "reference_fasta_fai": "ref/genome.fa.fai",
    "reads_bam": "reads/{sample}.bam",
    "reads_bam_bai": "reads/{sample}.bam.bai",
    "intervals_bed": "regions/{sample}.bed",
    "confident_bed": "regions/{sample}.bed",
    "truth_vcf": "truth/{sample}.vcf.gz",
    "truth_vcf_tbi": "truth/{sample}.vcf.gz.tbi",
    "repeat_catalog": "ref/genome.repeats.parquet",
}
SAMPLES = ("S1", "S2")
CALLERS = ("freebayes", "gatk", "pop_var_caller", "deepvariant")
COLUMNS = ("caller", "sample_id", "manifest", "output_dir", "log", "cell", "expect.run.run_id")


def _manifest(sample: str, caller: str, run_id: str, **overrides: object) -> str:
    inputs = {key: value.format(sample=sample) for key, value in INPUTS.items()}
    inputs.update({key: value for key, value in overrides.items() if key in INPUTS})
    for key, value in overrides.items():
        if key in INPUTS and value is None:
            del inputs[key]
    params = {"model_type": overrides.get("model_type", "WGS" if caller == "deepvariant" else None)}
    if "parameters" in overrides:
        params["parameters"] = overrides["parameters"]
    lines = [
        "run:",
        f"  run_id: {run_id}",
        f"  sample_id: {overrides.get('declared_sample', sample)}",
        f"  caller: {overrides.get('declared_caller', caller)}",
        "inputs:",
        "  reference_build: GRCh38",
        *(f"  {key}: {value}" for key, value in inputs.items()),
        "params:",
        *(f"  {key}: {'null' if value is None else value}" for key, value in params.items()),
        f"caller_args: {overrides.get('caller_args', [])}",
    ]
    return "\n".join(lines) + "\n"


class Study:
    """A temporary study: inputs, manifests, a plan, and stub podman/python."""

    def __init__(self, root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        self.root = root
        self.record = root.parent / "calls.jsonl"
        self.monkeypatch = monkeypatch
        for sample in SAMPLES:
            for value in INPUTS.values():
                path = root / value.format(sample=sample)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("x\n", encoding="utf-8")
        (root / "ref" / "genome.dict").write_text("x\n", encoding="utf-8")
        stubs = root.parent / "stubs"
        stubs.mkdir()
        for name in ("podman", "host-python"):
            stub = stubs / name
            stub.write_text(STUB.format(python=sys.executable), encoding="utf-8")
            stub.chmod(0o755)
        self.host_python = stubs / "host-python"
        self.rows: list[dict[str, str]] = []
        for caller in CALLERS:
            for sample in SAMPLES:
                self.add(caller, sample)
        monkeypatch.chdir(root)
        monkeypatch.setenv("PATH", f"{stubs}{os.pathsep}{os.environ.get('PATH', '')}")
        monkeypatch.setenv("STUB_RECORD", str(self.record))
        monkeypatch.setenv("STUB_WORKSPACE", str(root))
        for name in (
            "SNP_PIPELINE_IN_CONTAINER",
            "SNP_PIPELINE_HOST_PYTHON",
            "SNP_PIPELINE_CONTAINER_NAME",
            "SNP_PIPELINE_CONTAINER_PYTHON",
            "SNP_PIPELINE_IMAGE",
            "SNP_PIPELINE_CALLER_IMAGE_ID",
            "SNP_PIPELINE_CALLER_LOCK_WAIT",
            "STUB_FAIL",
            "STUB_MISSING_IMAGES",
            "STUB_NO_CONTAINER",
            "STUB_RUNNING",
        ):
            monkeypatch.delenv(name, raising=False)

    def add(self, caller: str, sample: str, **overrides: object) -> dict[str, str]:
        run_id = f"run_{sample.lower()}"
        manifest = Path("manifests") / f"{sample}.{caller}.yaml"
        (self.root / manifest).parent.mkdir(parents=True, exist_ok=True)
        (self.root / manifest).write_text(
            _manifest(sample, caller, run_id, **overrides), encoding="utf-8"
        )
        row = {
            "caller": caller,
            "sample_id": sample,
            "manifest": str(manifest),
            "output_dir": f"results/sweep/{caller}/{sample}",
            "log": f"results/sweep/logs/{sample}.{caller}.log",
            "cell": f"{caller}/{sample}",
            "expect.run.run_id": run_id,
        }
        existing = [
            index for index, item in enumerate(self.rows) if item["manifest"] == str(manifest)
        ]
        if existing:
            self.rows[existing[0]] = row
        else:
            self.rows.append(row)
        return row

    def plan(self, columns: tuple[str, ...] = COLUMNS) -> Path:
        path = self.root.parent / "plan.tsv"
        lines = ["\t".join(columns)]
        lines += ["\t".join(row[column] for column in columns) for row in self.rows]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def args(self, *extra: str, plan: Path | None = None) -> list[str]:
        return [
            "--plan",
            str(plan or self.plan()),
            "--lock",
            "results/.sweep.lock",
            "--container-name",
            CONTAINER,
            "--container-python",
            CONTAINER_PYTHON,
            "--image",
            IMAGE,
            "--host-python",
            str(self.host_python),
            "--caller-image",
            CALLER_IMAGE,
            *extra,
        ]

    def calls(self, kind: str = "run_caller") -> list[dict[str, object]]:
        if not self.record.exists():
            return []
        lines = self.record.read_text(encoding="utf-8").splitlines()
        return [call for call in map(json.loads, lines) if call["kind"] == kind]


@pytest.fixture
def study(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Study:
    root = tmp_path / "study"
    root.mkdir()
    return Study(root, monkeypatch)


def _container_command(row: dict[str, str], *extra: str) -> list[str]:
    return [
        "podman",
        "exec",
        "--workdir",
        "/workspace",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE={IMAGE}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_ID=sha256:id-of-{IMAGE}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=sha256:digest-of-{IMAGE}",
        CONTAINER,
        CONTAINER_PYTHON,
        "-m",
        "snp_pipeline.run_caller",
        "--caller",
        row["caller"],
        "--manifest",
        row["manifest"],
        "--output-dir",
        row["output_dir"],
        *extra,
    ]


def _host_command(study: Study, row: dict[str, str], *extra: str) -> list[str]:
    return [
        str(study.host_python),
        "-m",
        "snp_pipeline.run_caller",
        "--caller",
        row["caller"],
        "--manifest",
        row["manifest"],
        "--output-dir",
        row["output_dir"],
        *extra,
    ]


def _expected_command(study: Study, row: dict[str, str], *extra: str) -> list[str]:
    if row["caller"] == "deepvariant":
        return _host_command(study, row, *extra)
    return _container_command(row, *extra)


def _printed(output: str) -> list[tuple[list[str], str]]:
    commands = []
    for line in output.splitlines():
        if not line or line.startswith("["):
            continue
        words = shlex.split(line)
        assert words[-3] == ">>" and words[-1] == "2>&1", line
        commands.append((words[:-3], words[-2]))
    return commands


# --- the commands -----------------------------------------------------------


def test_print_commands_names_each_run_with_its_side_and_its_log(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    status = caller_sweep.main(study.args("--print-commands", "--caller-arg=--x=1"))

    assert status == 0, capsys.readouterr().err
    printed = _printed(capsys.readouterr().out)
    assert printed == [
        (_expected_command(study, row, "--caller-arg", "--x=1"), row["log"])
        for row in study.rows
    ]
    assert study.calls() == []
    assert not (study.root / "results").exists()


def test_a_run_executes_exactly_the_printed_command_into_its_log(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    assert caller_sweep.main(study.args("--print-commands")) == 0
    printed = _printed(capsys.readouterr().out)

    assert caller_sweep.main(study.args()) == 0

    calls = study.calls()
    assert [[Path(str(call["program"])).name, *call["args"]] for call in calls] == [
        [Path(command[0]).name, *command[1:]] for command, _log in printed
    ]
    assert [call["stdout"] for call in calls] == [
        str(study.root / log) for _command, log in printed
    ]
    first = study.rows[0]
    assert "caller output for" in (study.root / first["log"]).read_text(encoding="utf-8")


def test_inside_the_container_only_container_callers_run_and_with_its_python(
    study: Study, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")

    refused = caller_sweep.main(study.args("--print-commands", "--allow-in-container"))
    assert refused != 0
    assert "deepvariant must run on the host" in capsys.readouterr().err

    not_allowed = caller_sweep.main(
        study.args("--print-commands", "--select", "caller=gatk")
    )
    assert not_allowed != 0
    assert "must run on the host" in capsys.readouterr().err

    allowed = caller_sweep.main(
        study.args("--print-commands", "--allow-in-container", "--select", "caller=gatk")
    )
    assert allowed == 0
    gatk = [row for row in study.rows if row["caller"] == "gatk"]
    assert _printed(capsys.readouterr().out) == [
        (
            [CONTAINER_PYTHON, "-m", "snp_pipeline.run_caller", "--caller", "gatk",
             "--manifest", row["manifest"], "--output-dir", row["output_dir"]],
            row["log"],
        )
        for row in gatk
    ]


# --- the plan and the selection ---------------------------------------------


def test_a_plan_missing_a_required_column_is_refused(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    plan = study.plan(columns=("caller", "sample_id", "manifest", "output_dir"))

    assert caller_sweep.main(study.args("--print-commands", plan=plan)) != 0
    assert "log" in capsys.readouterr().err


def test_selection_narrows_the_plan_and_keeps_its_order(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    status = caller_sweep.main(
        study.args(
            "--print-commands",
            "--select", "sample_id=S2",
            "--select", "caller=deepvariant",
            "--select", "caller=freebayes",
        )
    )

    assert status == 0
    printed = _printed(capsys.readouterr().out)
    assert [command[command.index("--output-dir") + 1] for command, _ in printed] == [
        "results/sweep/freebayes/S2",
        "results/sweep/deepvariant/S2",
    ]


@pytest.mark.parametrize(
    ("selection", "message"),
    [
        ("caller=hipstr", "caller must be one of"),
        ("colour=red", "colour is not a column"),
        ("sample_id", "AXIS=VALUE"),
        ("manifest=manifests/S1.gatk.yaml", "manifest is not a column"),
    ],
)
def test_a_selection_that_names_nothing_in_the_plan_is_refused(
    study: Study, capsys: pytest.CaptureFixture[str], selection: str, message: str
) -> None:
    assert caller_sweep.main(study.args("--print-commands", "--select", selection)) != 0
    assert message in capsys.readouterr().err


# --- validation before anything runs ----------------------------------------


@pytest.mark.parametrize(
    ("caller", "overrides", "message"),
    [
        ("gatk", {"declared_caller": "freebayes"}, "declares caller 'freebayes', expected 'gatk'"),
        ("gatk", {"declared_sample": "S9"}, "declares sample_id 'S9', expected 'S1'"),
        ("gatk", {"truth_vcf": "truth/absent.vcf.gz"}, "truth_vcf does not exist"),
        ("freebayes", {"reference_fasta_fai": None}, "names no reference_fasta_fai"),
        ("deepvariant", {"model_type": None}, "names no params.model_type"),
        ("pop_var_caller", {"repeat_catalog": None}, "names no repeat_catalog"),
        (
            "pop_var_caller",
            {"parameters": "fits/absent.toml"},
            "params.parameters does not exist: fits/absent.toml",
        ),
    ],
)
def test_a_manifest_that_does_not_hold_up_stops_the_sweep_before_any_run(
    study: Study,
    capsys: pytest.CaptureFixture[str],
    caller: str,
    overrides: dict[str, object],
    message: str,
) -> None:
    study.add(caller, "S1", **overrides)

    assert caller_sweep.main(study.args()) != 0
    assert message in capsys.readouterr().err
    assert study.calls() == []


def test_a_generic_path_only_pop_var_caller_manifest_needs_no_repeat_catalog(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    """Its walk reads no catalog (pvc 04077a95), so none is required."""
    study.add(
        "pop_var_caller", "S1", repeat_catalog=None,
        caller_args=["--walk-arg", "--generic-path-only"],
    )

    assert caller_sweep.main(study.args("--print-commands")) == 0, capsys.readouterr().err


def test_a_generic_path_only_pop_var_caller_manifest_naming_a_catalog_stops_the_sweep(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    """One rule with caller_interface: a run that reads no catalog names none."""
    study.add("pop_var_caller", "S1", caller_args=["--walk-arg", "--generic-path-only"])

    assert caller_sweep.main(study.args()) != 0
    assert "--generic-path-only, which reads none" in capsys.readouterr().err
    assert study.calls() == []


def test_the_sweep_reads_a_walk_argument_as_the_wrapper_does(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    """Pairs of --walk-arg <arg>, as caller_interface splits them: a
    --generic-path-only that is the call's, or a --walk-arg's value, is no walk's."""
    study.add(
        "pop_var_caller", "S1", repeat_catalog=None,
        caller_args=["--walk-arg", "--max-depth", "--walk-arg", "500", "--generic-path-only"],
    )

    assert caller_sweep.main(study.args()) != 0
    assert "generate-psps option" in capsys.readouterr().err
    assert study.calls() == []


def test_a_pop_var_caller_manifest_may_name_a_parameters_file_that_exists(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    (study.root / "fits").mkdir()
    (study.root / "fits" / "cohort.toml").write_text("x\n", encoding="utf-8")
    study.add("pop_var_caller", "S1", parameters="fits/cohort.toml")

    assert caller_sweep.main(study.args("--print-commands")) == 0, capsys.readouterr().err


def test_a_manifest_value_the_plan_expects_otherwise_is_refused(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    row = study.add("gatk", "S2")
    row["expect.run.run_id"] = "run_other"

    assert caller_sweep.main(study.args()) != 0
    err = capsys.readouterr().err
    assert "run.run_id" in err
    assert "'run_s2'" in err and "'run_other'" in err
    assert study.calls() == []


def test_an_expectation_on_an_input_compares_the_manifest_value(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    columns = (*COLUMNS, "expect.inputs.intervals_bed")
    for row in study.rows:
        row["expect.inputs.intervals_bed"] = f"regions/{row['sample_id']}.bed"
    assert caller_sweep.main(study.args("--print-commands", plan=study.plan(columns))) == 0
    capsys.readouterr()

    study.rows[3]["expect.inputs.intervals_bed"] = "regions/shared.bed"
    assert caller_sweep.main(study.args("--print-commands", plan=study.plan(columns))) != 0
    assert "inputs.intervals_bed" in capsys.readouterr().err


def test_gatk_needs_the_sequence_dictionary_beside_the_reference(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    (study.root / "ref" / "genome.dict").unlink()

    assert caller_sweep.main(study.args("--select", "caller=freebayes", "--check-only")) == 0
    capsys.readouterr()
    assert caller_sweep.main(study.args("--select", "caller=gatk", "--check-only")) != 0
    assert "ref/genome.dict does not exist" in capsys.readouterr().err


def test_deepvariant_inputs_must_resolve_inside_the_study(
    study: Study, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    outside = tmp_path / "elsewhere.bam"
    outside.write_text("x\n", encoding="utf-8")
    (study.root / "reads" / "linked.bam").symlink_to(outside)
    study.add("deepvariant", "S1", reads_bam="reads/linked.bam")
    study.add("gatk", "S1", reads_bam="reads/linked.bam")

    assert caller_sweep.main(study.args("--select", "caller=gatk", "--check-only")) == 0
    capsys.readouterr()
    assert caller_sweep.main(study.args("--select", "caller=deepvariant", "--check-only")) != 0
    assert "resolves outside" in capsys.readouterr().err


# --- the container and the images -------------------------------------------


@pytest.mark.parametrize(
    ("variable", "value", "message"),
    [
        ("STUB_MISSING_IMAGES", IMAGE, f"Cannot inspect image {IMAGE}"),
        ("STUB_MISSING_IMAGES", CALLER_IMAGE, f"Cannot inspect image {CALLER_IMAGE}"),
        ("STUB_NO_CONTAINER", "1", "does not exist"),
        ("STUB_RUNNING", "false", "is not running"),
        ("STUB_WORKSPACE", "/somewhere/else", "mounts /somewhere/else at /workspace"),
    ],
)
def test_a_container_or_image_that_cannot_serve_the_runs_is_refused(
    study: Study,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    variable: str,
    value: str,
    message: str,
) -> None:
    monkeypatch.setenv(variable, value)

    assert caller_sweep.main(study.args("--print-commands")) != 0
    assert message in capsys.readouterr().err
    assert study.calls() == []


def test_host_callers_alone_never_touch_the_development_container(
    study: Study, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("STUB_NO_CONTAINER", "1")
    monkeypatch.setenv("STUB_MISSING_IMAGES", IMAGE)

    assert caller_sweep.main(study.args("--select", "caller=deepvariant")) == 0
    assert len(study.calls()) == len(SAMPLES)


def test_each_selected_caller_wrapper_is_asked_for_on_its_own_side(study: Study) -> None:
    assert caller_sweep.main(study.args("--check-only")) == 0

    asked = [
        (Path(str(call["program"])).name, call["args"][-1])
        for call in study.calls("toolkit_scripts")
    ]
    assert sorted(asked) == sorted(
        [
            ("podman", "run_freebayes.sh"),
            ("podman", "run_gatk.sh"),
            ("podman", "run_pop_var_caller.sh"),
            ("host-python", "run_deepvariant.sh"),
        ]
    )


# --- running: failures, resume, the locks -----------------------------------


def test_a_failed_run_is_reported_and_the_others_still_run(
    study: Study, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    failing = study.rows[1]["output_dir"]
    monkeypatch.setenv("STUB_FAIL", failing)

    assert caller_sweep.main(study.args()) == 1

    assert len(study.calls()) == len(study.rows)
    out = capsys.readouterr().out
    assert f"FAIL  {study.rows[1]['cell']}" in out
    assert "failed (1)" in out
    assert f"{failing}/exit_status.json" in out


def test_without_resume_every_selected_run_is_started_again(study: Study) -> None:
    assert caller_sweep.main(study.args()) == 0
    assert caller_sweep.main(study.args()) == 0

    assert len(study.calls()) == 2 * len(study.rows)


def test_resume_skips_successes_and_clears_and_retries_the_rest(
    study: Study, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    failing = study.rows[0]["output_dir"]
    monkeypatch.setenv("STUB_FAIL", failing)
    assert caller_sweep.main(study.args("--resume")) == 1
    leftover = study.root / failing / "partial.tmp"
    leftover.write_text("half a run\n", encoding="utf-8")
    monkeypatch.delenv("STUB_FAIL")
    first_round = len(study.calls())

    assert caller_sweep.main(study.args("--resume")) == 0

    retried = study.calls()[first_round:]
    assert [call["args"][call["args"].index("--output-dir") + 1] for call in retried] == [
        failing
    ]
    assert not leftover.exists()
    assert f"{len(study.rows) - 1} already succeeded, 1 to run" in capsys.readouterr().out

    assert caller_sweep.main(study.args("--resume", "--force")) == 0
    assert len(study.calls()) == first_round + 1 + len(study.rows)


def test_check_only_reports_what_resume_would_run(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    done = study.root / study.rows[0]["output_dir"]
    done.mkdir(parents=True)
    (done / "exit_status.json").write_text('{"success": true}', encoding="utf-8")

    assert caller_sweep.main(study.args("--resume", "--check-only")) == 0

    out = capsys.readouterr().out
    assert f"{len(study.rows) - 1} to run" in out
    assert out.count("TODO") == len(study.rows) - 1
    assert study.calls() == []


def _resume_one(study: Study, row: dict, *flags: str) -> int:
    return caller_sweep.main(
        study.args("--resume", "--select", f"caller={row['caller']}",
                   "--select", f"sample_id={row['sample_id']}", *flags)
    )


def _slot_writing(study: Study, output_dir: str):
    """A live managed run of that directory, as run_caller reserves it."""
    return acquire_slot(
        study.root, threads=1, memory_gb=1, output_dir=output_dir, label="live run"
    )


@pytest.mark.usefixtures("bounded_wait")
def test_resume_does_not_clear_a_directory_a_live_run_is_writing(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    row = study.rows[0]
    partial = study.root / row["output_dir"]
    partial.mkdir(parents=True)
    (partial / "raw.vcf.gz").write_text("still being written\n", encoding="utf-8")

    # Spelled as run_caller in the container would: relative to the study root.
    with _slot_writing(study, row["output_dir"]):
        status = _resume_one(study, row, "--caller-lock-wait", "1")

    assert status == 1
    assert (partial / "raw.vcf.gz").exists()
    assert study.calls() == []
    assert "live caller run" in capsys.readouterr().out


@pytest.mark.usefixtures("bounded_wait")
def test_resume_clears_a_directory_beside_live_runs_of_other_directories(
    study: Study,
) -> None:
    """Runs of other cells go on in parallel; they do not hold this one back."""
    row, other = study.rows[0], study.rows[1]
    partial = study.root / row["output_dir"]
    partial.mkdir(parents=True)
    (partial / "raw.vcf.gz").write_text("left by a dead run\n", encoding="utf-8")

    with _slot_writing(study, other["output_dir"]):
        status = _resume_one(study, row, "--caller-lock-wait", "1")

    assert status == 0
    assert not (partial / "raw.vcf.gz").exists()
    assert len(study.calls()) == 1
    assert len(reservation_files(study.root)) == 0


@pytest.mark.usefixtures("bounded_wait")
def test_resume_does_not_clear_anything_while_the_whole_budget_is_held(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    """An exclusive run names no directory, so any may be its."""
    row = study.rows[0]
    partial = study.root / row["output_dir"]
    partial.mkdir(parents=True)
    (partial / "raw.vcf.gz").write_text("still being written\n", encoding="utf-8")

    with reserve_whole_caller_budget(study.root, label="HipSTR"):
        status = _resume_one(study, row, "--caller-lock-wait", "1")

    assert status == 1
    assert (partial / "raw.vcf.gz").exists()
    assert "live caller run" in capsys.readouterr().out


def test_resume_keeps_a_run_that_finished_while_it_waited(
    study: Study, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    row = study.rows[0]
    finished = study.root / row["output_dir"]
    finished.mkdir(parents=True)
    (finished / "raw.vcf.gz").write_text("complete\n", encoding="utf-8")
    plan = study.plan()
    # The run looks partial when the sweep plans, and complete once the lock
    # is free: what an interrupted container caller does.
    original = caller_sweep.output_directory_quiet

    def finish_while_waiting(*args: object, **kwargs: object):
        (finished / "exit_status.json").write_text('{"success": true}', encoding="utf-8")
        return original(*args, **kwargs)

    monkeypatch.setattr(caller_sweep, "output_directory_quiet", finish_while_waiting)
    status = caller_sweep.main(
        study.args("--resume", "--select", f"caller={row['caller']}",
                   "--select", f"sample_id={row['sample_id']}", plan=plan)
    )

    assert status == 0
    assert (finished / "raw.vcf.gz").exists()
    assert study.calls() == []
    assert "completed while this rerun was waiting" in capsys.readouterr().out


def test_a_held_sweep_lock_refuses_a_second_sweep(
    study: Study, capsys: pytest.CaptureFixture[str]
) -> None:
    lock = study.root / "results" / ".sweep.lock"
    lock.parent.mkdir(parents=True)
    with lock.open("w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        status = caller_sweep.main(study.args())

    assert status != 0
    assert "Another sweep holds" in capsys.readouterr().err
    assert study.calls() == []


def test_timings_record_each_run_under_the_plan_s_own_columns(
    study: Study, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("STUB_FAIL", study.rows[2]["output_dir"])
    timings = study.root / "results" / "sweep" / "timings.tsv"

    caller_sweep.main(study.args("--timings", "results/sweep/timings.tsv"))

    lines = timings.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "caller\tsample_id\tseconds\tstatus"
    rows = [line.split("\t") for line in lines[1:]]
    assert [(row[0], row[1], row[3]) for row in rows] == [
        (row["caller"], row["sample_id"], "fail" if index == 2 else "ok")
        for index, row in enumerate(study.rows)
    ]
    assert all(row[2].isdigit() for row in rows)


def test_the_toolkit_tree_gains_nothing(study: Study) -> None:
    before = sorted(path.name for path in TOOLKIT.iterdir())

    caller_sweep.main(study.args("--resume", "--timings", "results/sweep/timings.tsv"))

    assert sorted(path.name for path in TOOLKIT.iterdir()) == before


def test_the_example_plan_reads_as_a_sweep_of_two_axes() -> None:
    path = TOOLKIT / "config" / "caller_sweep_plan.example.tsv"

    plan = caller_sweep.read_plan(path.read_text(encoding="utf-8").splitlines(), str(path))

    assert plan.axes == ("coverage", "seed", "sample_id", "caller")
    assert [run.cell for run in caller_sweep.select_runs(plan, ["caller=deepvariant"])] == [
        "10x.seed42.HG002.deepvariant",
        "30x.seed42.HG002.deepvariant",
    ]
    assert dict(plan.runs[0].expectations) == {
        "run.run_id": "coverage_hg002_10x_seed42_freebayes",
        "inputs.reads_bam": "source/coverage/HG002/HG002.10x.seed42.bam",
    }
