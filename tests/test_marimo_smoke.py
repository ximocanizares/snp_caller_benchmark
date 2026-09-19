from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


def test_marimo_notebooks_export_html_without_project_results(tmp_path: Path) -> None:
    project_root = Path(__file__).resolve().parents[1]
    output_dir = tmp_path / "html"
    output_dir.mkdir()
    # A notebook reads its tables from the configured results root, so the
    # export needs a layout like anything else does. Pointing it at an empty
    # one is the point: the pages must render with no results present.
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: smoke\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {tmp_path / 'empty_results'}\n"
    )
    env = {
        **os.environ,
        "PYTHONPATH": str(project_root / "src"),
        "GIAB_SAMPLE_ID": "HG002",
        "GIAB_REPEATABILITY_ROOT": str(tmp_path / "empty_repeatability"),
        "SNP_PIPELINE_CONFIG": str(machine),
    }

    for notebook in (
        "marimo/trio_dashboard.py",
        "marimo/trio_summary_dashboard.py",
        "marimo/mendelian_dashboard.py",
        "marimo/repeatability_dashboard.py",
        "marimo/caller_version_dashboard.py",
        "marimo/population_dashboard.py",
    ):
        output = output_dir / f"{Path(notebook).stem}.html"
        subprocess.run(
            [
                sys.executable,
                "-m",
                "marimo",
                "export",
                "html",
                "--no-include-code",
                "--force",
                "--output",
                str(output),
                str(project_root / notebook),
            ],
            check=True,
            cwd=tmp_path,
            env=env,
            timeout=120,
        )
        assert output.exists()
