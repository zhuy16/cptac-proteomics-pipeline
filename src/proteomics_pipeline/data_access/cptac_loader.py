from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from proteomics_pipeline.config import COHORTS, CohortConfig


@dataclass
class LoadedCohortTables:
    proteomics: pd.DataFrame
    transcriptomics: pd.DataFrame
    clinical: pd.DataFrame
    followup: pd.DataFrame
    somatic_mutation: pd.DataFrame


def _load_dataset_class(dataset_class: str):
    import cptac

    dataset_factory = getattr(cptac, dataset_class)
    return dataset_factory()


def load_cohort_tables(cohort_name: str) -> LoadedCohortTables:
    cohort = COHORTS[cohort_name]
    dataset = _load_dataset_class(cohort.dataset_class)
    return LoadedCohortTables(
        proteomics=dataset.get_proteomics(cohort.proteomics_source),
        transcriptomics=dataset.get_transcriptomics(cohort.transcriptomics_source),
        clinical=dataset.get_clinical(cohort.clinical_source),
        followup=dataset.get_followup(cohort.followup_source),
        somatic_mutation=dataset.get_somatic_mutation(cohort.somatic_mutation_source),
    )


def get_cohort_config(cohort_name: str) -> CohortConfig:
    try:
        return COHORTS[cohort_name]
    except KeyError as error:
        supported = ", ".join(sorted(COHORTS))
        raise ValueError(f"Unsupported cohort '{cohort_name}'. Expected one of: {supported}") from error
