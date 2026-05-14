from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class CohortConfig:
    name: str
    label: str
    dataset_class: str
    proteomics_source: str = "umich"
    transcriptomics_source: str = "bcm"
    clinical_source: str = "mssm"
    followup_source: str = "mssm"
    somatic_mutation_source: str = "harmonized"


COHORTS: dict[str, CohortConfig] = {
    "luad": CohortConfig(name="luad", label="Lung adenocarcinoma", dataset_class="Luad"),
    "brca": CohortConfig(name="brca", label="Breast invasive carcinoma", dataset_class="Brca"),
}


@dataclass(frozen=True)
class PipelineConfig:
    root_dir: Path
    output_dir: Path
    raw_dir: Path
    interim_dir: Path
    processed_dir: Path
    figures_dir: Path
    dashboard_dir: Path
    max_missing_fraction: float = 0.3
    enable_quantile_normalization: bool = False
    wgcna_soft_power: int = 6
    biomarker_top_n: int = 25
    cohorts: dict[str, CohortConfig] = field(default_factory=lambda: COHORTS)


def build_default_config(root_dir: Path) -> PipelineConfig:
    output_dir = root_dir / "outputs"
    return PipelineConfig(
        root_dir=root_dir,
        output_dir=output_dir,
        raw_dir=output_dir / "raw",
        interim_dir=output_dir / "interim",
        processed_dir=output_dir / "processed",
        figures_dir=output_dir / "figures",
        dashboard_dir=output_dir / "dashboard",
    )


DEFAULT_CONFIG = build_default_config(Path(__file__).resolve().parents[2])
