import math

import pandas as pd

from proteomics_pipeline.preprocessing.normalize import filter_by_missingness, median_center, summarize_matrix


def test_filter_by_missingness_drops_sparse_columns() -> None:
    frame = pd.DataFrame(
        {
            "keep": [1.0, 2.0, None, 4.0],
            "drop": [None, None, 1.0, None],
        }
    )

    filtered = filter_by_missingness(frame, max_missing_fraction=0.5)

    assert list(filtered.columns) == ["keep"]


def test_median_center_shifts_each_column_to_zero() -> None:
    frame = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [10.0, 20.0, 30.0]})

    centered = median_center(frame)

    assert centered["a"].median() == 0.0
    assert centered["b"].median() == 0.0


def test_summarize_matrix_returns_expected_shape_and_missingness() -> None:
    frame = pd.DataFrame({"a": [1.0, None], "b": [3.0, 5.0]})

    summary = summarize_matrix(frame)

    assert summary["rows"] == 2.0
    assert summary["columns"] == 2.0
    assert math.isclose(summary["missing_fraction"], 0.25)
