from __future__ import annotations

import pandas as pd


def rank_proteins(results: pd.DataFrame, score_column: str = "logFC") -> pd.Series:
    ranked = results[[score_column]].dropna().sort_values(score_column, ascending=False)
    return ranked[score_column]
