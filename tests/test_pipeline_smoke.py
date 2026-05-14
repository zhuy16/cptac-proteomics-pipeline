from pathlib import Path

from proteomics_pipeline.config import COHORTS, build_default_config
from proteomics_pipeline.pipeline import initialize_output_dirs


def test_initialize_output_dirs_creates_cohort_folders(tmp_path: Path) -> None:
    config = build_default_config(tmp_path)

    initialize_output_dirs(config)

    assert config.output_dir.exists()
    for cohort_name in COHORTS:
        assert (config.interim_dir / cohort_name).exists()
        assert (config.processed_dir / cohort_name).exists()
        assert (config.dashboard_dir / cohort_name).exists()
