from __future__ import annotations

import subprocess
from pathlib import Path

import pandas as pd


def export_differential_expression_inputs(
    proteomics: pd.DataFrame,
    sample_metadata: pd.DataFrame,
    output_dir: Path,
) -> tuple[Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    matrix_path = output_dir / "proteomics_matrix.tsv"
    design_path = output_dir / "design.tsv"
    proteomics.to_csv(matrix_path, sep="\t")
    sample_metadata.to_csv(design_path, sep="\t", index=False)
    return matrix_path, design_path


def run_differential_expression(script_path: Path, config_path: Path) -> subprocess.CompletedProcess[str]:
    completed = subprocess.run(
        ["Rscript", str(script_path), str(config_path)],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        stderr = completed.stderr.strip()
        stdout = completed.stdout.strip()
        message = f"R stage failed for {script_path.name} with config {config_path}."
        if stderr:
            message += f"\n[stderr]\n{stderr}"
        if stdout:
            message += f"\n[stdout]\n{stdout}"
        raise RuntimeError(message)
    return completed
