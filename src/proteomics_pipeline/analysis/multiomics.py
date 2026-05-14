from __future__ import annotations

import pandas as pd


def protein_rna_correlation(proteomics: pd.DataFrame, transcriptomics: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    shared_samples = proteomics.index.intersection(transcriptomics.index)
    rows: list[dict[str, float | str]] = []

    for gene in genes:
        protein_columns = [column for column in proteomics.columns if str(column).startswith(gene)]
        transcript_columns = [column for column in transcriptomics.columns if str(column).startswith(gene)]
        if not protein_columns or not transcript_columns:
            continue
        protein_series = proteomics.loc[shared_samples, protein_columns[0]]
        transcript_series = transcriptomics.loc[shared_samples, transcript_columns[0]]
        correlation = protein_series.corr(transcript_series)
        rows.append({"gene": gene, "correlation": float(correlation)})

    return pd.DataFrame(rows)
