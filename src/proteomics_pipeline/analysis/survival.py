from __future__ import annotations

import pandas as pd


def build_survival_table(
    clinical: pd.DataFrame,
    followup: pd.DataFrame,
    features: pd.DataFrame,
    patient_id_column: str = "Patient_ID",
) -> pd.DataFrame:
    clinical_reset = clinical.reset_index().rename(columns={clinical.index.name or "index": patient_id_column})
    followup_reset = followup.reset_index().rename(columns={followup.index.name or "index": patient_id_column})
    features_reset = features.reset_index().rename(columns={features.index.name or "index": patient_id_column})
    merged = clinical_reset.merge(followup_reset, on=patient_id_column, how="left")
    return merged.merge(features_reset, on=patient_id_column, how="inner")
