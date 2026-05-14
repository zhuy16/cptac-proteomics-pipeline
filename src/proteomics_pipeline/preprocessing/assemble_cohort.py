from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from proteomics_pipeline.data_access.cptac_loader import LoadedCohortTables


def flatten_multiindex_columns(frame: pd.DataFrame) -> pd.DataFrame:
    if not isinstance(frame.columns, pd.MultiIndex):
        return frame.copy()

    flattened = frame.copy()
    flattened.columns = [
        "_".join(str(part) for part in column if part not in (None, ""))
        for column in flattened.columns.to_flat_index()
    ]
    return flattened


def drop_duplicate_columns(frame: pd.DataFrame) -> pd.DataFrame:
    return frame.loc[:, ~frame.columns.duplicated()].copy()


@dataclass
class AssembledCohort:
    proteomics: pd.DataFrame
    transcriptomics: pd.DataFrame
    clinical: pd.DataFrame
    followup: pd.DataFrame
    somatic_mutation: pd.DataFrame
    proteomics_with_clinical: pd.DataFrame


def assemble_loaded_tables(tables: LoadedCohortTables) -> AssembledCohort:
    clinical = drop_duplicate_columns(flatten_multiindex_columns(tables.clinical))
    proteomics = drop_duplicate_columns(flatten_multiindex_columns(tables.proteomics))
    transcriptomics = drop_duplicate_columns(flatten_multiindex_columns(tables.transcriptomics))
    followup = drop_duplicate_columns(flatten_multiindex_columns(tables.followup))
    somatic_mutation = drop_duplicate_columns(flatten_multiindex_columns(tables.somatic_mutation))

    proteomics_with_clinical = clinical.join(proteomics, how="inner")

    return AssembledCohort(
        proteomics=proteomics,
        transcriptomics=transcriptomics,
        clinical=clinical,
        followup=followup,
        somatic_mutation=somatic_mutation,
        proteomics_with_clinical=proteomics_with_clinical,
    )
