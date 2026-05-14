from __future__ import annotations

import numpy as np
import pandas as pd


def filter_by_missingness(frame: pd.DataFrame, max_missing_fraction: float) -> pd.DataFrame:
    missing_fraction = frame.isna().mean(axis=0)
    kept_columns = missing_fraction[missing_fraction <= max_missing_fraction].index
    return frame.loc[:, kept_columns].copy()


def median_center(frame: pd.DataFrame) -> pd.DataFrame:
    medians = frame.median(axis=0, numeric_only=True)
    return frame.subtract(medians, axis=1)


def quantile_normalize(frame: pd.DataFrame) -> pd.DataFrame:
    ranks = frame.rank(method="first").stack().astype(int)
    sorted_values = pd.DataFrame(np.sort(frame.to_numpy(), axis=0), index=np.arange(1, len(frame.index) + 1))
    mean_by_rank = sorted_values.mean(axis=1)
    normalized = ranks.map(mean_by_rank).unstack()
    normalized.index = frame.index
    normalized.columns = frame.columns
    return normalized


def summarize_matrix(frame: pd.DataFrame) -> dict[str, float]:
    values = frame.to_numpy(dtype=float)
    return {
        "rows": float(frame.shape[0]),
        "columns": float(frame.shape[1]),
        "missing_fraction": float(np.isnan(values).mean()),
        "global_mean": float(np.nanmean(values)),
        "global_std": float(np.nanstd(values)),
    }
