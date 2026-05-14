from __future__ import annotations

import pandas as pd


def select_top_features(results: pd.DataFrame, effect_column: str, top_n: int) -> pd.DataFrame:
    return results.reindex(results[effect_column].abs().sort_values(ascending=False).index).head(top_n).copy()
