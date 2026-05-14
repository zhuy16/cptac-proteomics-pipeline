from pathlib import Path

import pandas as pd

from proteomics_pipeline.config import build_default_config
from proteomics_pipeline.pipeline import assemble_cohort_artifacts, initialize_output_dirs


class DummyLoadedTables:
    def __init__(self) -> None:
        self.proteomics = pd.DataFrame({"P1": [0.2, 0.4]}, index=["S1", "S2"])
        self.transcriptomics = pd.DataFrame({"G1": [1.0, 2.0]}, index=["S1", "S2"])
        self.clinical = pd.DataFrame(
            {"type_of_analyzed_samples": ["Tumor", "Normal"]},
            index=["S1", "S2"],
        )
        self.followup = pd.DataFrame({"days": [100, 200]}, index=["S1", "S2"])
        self.somatic_mutation = pd.DataFrame({"Gene": ["TP53"]}, index=["S1"])


def test_assemble_cohort_artifacts_writes_runner_configs(tmp_path: Path, monkeypatch) -> None:
    from proteomics_pipeline import pipeline as pipeline_module

    config = build_default_config(tmp_path)
    initialize_output_dirs(config)
    monkeypatch.setattr(pipeline_module, "load_cohort_tables", lambda cohort_name: DummyLoadedTables())

    summary = assemble_cohort_artifacts("luad", config)

    assert summary["cohort"] == "luad"
    assert (config.interim_dir / "luad" / "differential_expression" / "config.yml").exists()
    assert (config.interim_dir / "luad" / "wgcna" / "config.yml").exists()
    assert (config.dashboard_dir / "luad" / "summary.json").exists()
