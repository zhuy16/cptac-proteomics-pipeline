from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st


ROOT_DIR = Path(__file__).resolve().parents[1]
DASHBOARD_DIR = ROOT_DIR / "outputs" / "dashboard"
PROCESSED_DIR = ROOT_DIR / "outputs" / "processed"


def load_summary(cohort: str) -> dict:
    summary_path = DASHBOARD_DIR / cohort / "summary.json"
    if not summary_path.exists():
        return {"message": "No cached artifacts found for this cohort yet."}
    return json.loads(summary_path.read_text(encoding="utf-8"))


def maybe_load_table(path: Path) -> pd.DataFrame | None:
    if not path.exists():
        return None
    return pd.read_csv(path, sep="\t")


def maybe_load_indexed_table(path: Path) -> pd.DataFrame | None:
    if not path.exists():
        return None
    return pd.read_csv(path, sep="\t", index_col=0)


def coerce_de_columns(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    if "adj.P.Val" in out.columns:
        out["adj.P.Val"] = pd.to_numeric(out["adj.P.Val"], errors="coerce")
    if "logFC" in out.columns:
        out["logFC"] = pd.to_numeric(out["logFC"], errors="coerce")
    return out


def dataframe_to_tsv_bytes(frame: pd.DataFrame) -> bytes:
    return frame.to_csv(sep="\t", index=False).encode("utf-8")


def safe_numeric_series(frame: pd.DataFrame, column: str) -> pd.Series:
    if column not in frame.columns:
        return pd.Series(dtype="float64")
    return pd.to_numeric(frame[column], errors="coerce")


def cohort_de_stats(cohort_name: str, fdr: float, abs_logfc: float) -> dict[str, float | int]:
    de = maybe_load_table(PROCESSED_DIR / cohort_name / "differential_expression_results.tsv")
    if de is None:
        return {"de_total": 0, "de_sig": 0}
    de = coerce_de_columns(de)
    if {"adj.P.Val", "logFC"}.issubset(de.columns):
        mask = (de["adj.P.Val"] <= fdr) & (de["logFC"].abs() >= abs_logfc)
        sig = int(mask.sum())
    elif "adj.P.Val" in de.columns:
        sig = int((de["adj.P.Val"] <= fdr).sum())
    else:
        sig = 0
    return {"de_total": int(len(de)), "de_sig": sig}


def cohort_wgcna_stats(cohort_name: str) -> dict[str, float | int]:
    modules = maybe_load_table(PROCESSED_DIR / cohort_name / "wgcna" / "module_assignments.tsv")
    if modules is None or "module_color" not in modules.columns:
        return {"wgcna_modules": 0, "largest_module_size": 0}
    counts = modules["module_color"].value_counts()
    return {"wgcna_modules": int(counts.shape[0]), "largest_module_size": int(counts.max())}


def cohort_correlation_stats(cohort_name: str) -> dict[str, float | int]:
    corr = maybe_load_table(PROCESSED_DIR / cohort_name / "protein_rna_correlations.tsv")
    if corr is None or "correlation" not in corr.columns:
        return {"corr_pairs": 0, "corr_mean_abs": 0.0}
    corr_values = pd.to_numeric(corr["correlation"], errors="coerce").dropna()
    if corr_values.empty:
        return {"corr_pairs": 0, "corr_mean_abs": 0.0}
    return {"corr_pairs": int(corr_values.shape[0]), "corr_mean_abs": float(corr_values.abs().mean())}


def cohort_biomarker_stats(cohort_name: str, top_n: int) -> dict[str, float | int]:
    biom = maybe_load_table(PROCESSED_DIR / cohort_name / "biomarkers.tsv")
    if biom is None or "abs_coefficient" not in biom.columns:
        return {"biomarker_count": 0, "top_abs_coef": 0.0}
    biom = biom.copy()
    biom["abs_coefficient"] = pd.to_numeric(biom["abs_coefficient"], errors="coerce")
    biom = biom.dropna(subset=["abs_coefficient"]).sort_values("abs_coefficient", ascending=False).head(top_n)
    if biom.empty:
        return {"biomarker_count": 0, "top_abs_coef": 0.0}
    return {"biomarker_count": int(biom.shape[0]), "top_abs_coef": float(biom["abs_coefficient"].iloc[0])}


st.set_page_config(page_title="CPTAC Proteomics Dashboard", layout="wide")
st.title("CPTAC Proteomics Dashboard")
cohort = st.selectbox("Cohort", ["luad", "brca"])
summary = load_summary(cohort)
st.caption("Dashboard reads cached pipeline outputs from outputs/ and does not rerun analysis steps.")

st.sidebar.header("Interactive Filters")
de_fdr_threshold = st.sidebar.slider("DE FDR Cutoff", min_value=0.001, max_value=0.25, value=0.05, step=0.001)
de_abs_logfc_threshold = st.sidebar.slider("DE |logFC| Cutoff", min_value=0.0, max_value=2.0, value=0.25, step=0.05)
de_top_n = st.sidebar.slider("DE Top Rows", min_value=10, max_value=200, value=30, step=5)
correlation_abs_threshold = st.sidebar.slider("Correlation |r| Cutoff", min_value=0.0, max_value=1.0, value=0.30, step=0.01)
biomarker_top_n = st.sidebar.slider("Biomarker Top Rows", min_value=10, max_value=200, value=30, step=5)
wgcna_top_modules = st.sidebar.slider("WGCNA Top Modules", min_value=5, max_value=30, value=15, step=1)
wgcna_top_traits = st.sidebar.slider("WGCNA Heatmap Trait Columns", min_value=5, max_value=50, value=25, step=1)

left, right = st.columns(2)
with left:
    st.subheader("QC Snapshot")
    if isinstance(summary, dict) and "proteomics_summary" in summary:
        metrics = summary["proteomics_summary"]
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Proteomics Rows", int(metrics.get("rows", 0)))
        m2.metric("Proteomics Columns", int(metrics.get("columns", 0)))
        m3.metric("Missing Fraction", f"{metrics.get('missing_fraction', 0.0):.3f}")
        m4.metric("Global Std", f"{metrics.get('global_std', 0.0):.3f}")
    else:
        st.warning(summary.get("message", "No summary available."))

    st.subheader("Differential Expression")
    de_results = maybe_load_table(PROCESSED_DIR / cohort / "differential_expression_results.tsv")
    if de_results is None:
        st.info("Run the differential expression stage for this cohort to populate results.")
    else:
        de_results = coerce_de_columns(de_results)
        de_filtered = de_results.copy()
        if {"adj.P.Val", "logFC"}.issubset(de_filtered.columns):
            de_filtered = de_filtered[
                (de_filtered["adj.P.Val"] <= de_fdr_threshold)
                & (de_filtered["logFC"].abs() >= de_abs_logfc_threshold)
            ]
        elif "adj.P.Val" in de_filtered.columns:
            de_filtered = de_filtered[de_filtered["adj.P.Val"] <= de_fdr_threshold]
        st.metric(
            f"Significant Proteins (adj.P.Val <= {de_fdr_threshold:.3f})",
            int(de_filtered.shape[0]),
        )
        if {"logFC", "adj.P.Val"}.issubset(de_results.columns):
            de_plot = de_results[["protein_id", "logFC", "adj.P.Val"]].dropna().copy()
            de_plot["neg_log10_adj_p"] = -(de_plot["adj.P.Val"].clip(lower=1e-300)).map(lambda x: np.log10(x))
            de_plot["is_significant"] = (
                (de_plot["adj.P.Val"] <= de_fdr_threshold)
                & (de_plot["logFC"].abs() >= de_abs_logfc_threshold)
            )
            fig = px.scatter(
                de_plot,
                x="logFC",
                y="neg_log10_adj_p",
                hover_name="protein_id",
                color="is_significant",
                title="Volcano Plot",
                opacity=0.6,
            )
            st.plotly_chart(fig, use_container_width=True)
        top_cols = [col for col in ["protein_id", "logFC", "adj.P.Val", "P.Value"] if col in de_filtered.columns]
        if top_cols:
            de_table = de_filtered.sort_values(by="adj.P.Val", ascending=True, na_position="last").head(de_top_n)
            st.dataframe(de_table[top_cols], use_container_width=True)
            st.download_button(
                label="Download Filtered DE (TSV)",
                data=dataframe_to_tsv_bytes(de_table),
                file_name=f"{cohort}_de_filtered.tsv",
                mime="text/tab-separated-values",
                key=f"download-de-{cohort}",
            )

with right:
    st.subheader("Survival View")
    survival_table = maybe_load_table(PROCESSED_DIR / cohort / "survival_table.tsv")
    stages = summary.get("stages", {}) if isinstance(summary, dict) else {}
    survival_stage = stages.get("survival", {}) if isinstance(stages, dict) else {}
    if survival_table is None:
        st.info("Run the survival stage for this cohort to populate outputs.")
    else:
        st.caption(f"Cox status: {survival_stage.get('cox_status', 'unknown')}")
        st.dataframe(survival_table.head(10))
        cox_path = survival_stage.get("cox_summary_path")
        if cox_path:
            cox_summary = maybe_load_table(Path(cox_path))
            if cox_summary is not None:
                st.caption("Cox summary (top rows)")
                st.dataframe(cox_summary.head(15), use_container_width=True)

st.subheader("Protein-RNA Correlation")
correlation_table = maybe_load_table(PROCESSED_DIR / cohort / "protein_rna_correlations.tsv")
if correlation_table is None or correlation_table.empty:
    st.info("Run the multi-omics stage for this cohort to populate correlation outputs.")
else:
    correlation_table["correlation"] = pd.to_numeric(correlation_table["correlation"], errors="coerce")
    correlation_filtered = correlation_table[correlation_table["correlation"].abs() >= correlation_abs_threshold].copy()
    corr_fig = px.histogram(correlation_table, x="correlation", nbins=40, title="Protein-RNA Correlation Distribution")
    st.plotly_chart(corr_fig, use_container_width=True)
    st.metric(f"Pairs with |r| >= {correlation_abs_threshold:.2f}", int(correlation_filtered.shape[0]))
    st.dataframe(correlation_filtered.head(25), use_container_width=True)
    st.download_button(
        label="Download Filtered Correlations (TSV)",
        data=dataframe_to_tsv_bytes(correlation_filtered),
        file_name=f"{cohort}_protein_rna_correlations_filtered.tsv",
        mime="text/tab-separated-values",
        key=f"download-corr-{cohort}",
    )

st.subheader("Biomarker Panel")
biomarkers = maybe_load_table(PROCESSED_DIR / cohort / "biomarkers.tsv")
if biomarkers is None:
    st.info("Run the biomarker stage for this cohort to populate biomarker outputs.")
else:
    biomarkers = biomarkers.copy()
    biomarkers["abs_coefficient"] = safe_numeric_series(biomarkers, "abs_coefficient")
    biomarkers_filtered = biomarkers.sort_values("abs_coefficient", ascending=False, na_position="last").head(biomarker_top_n)
    display_cols = [col for col in ["protein_id", "coefficient", "abs_coefficient"] if col in biomarkers.columns]
    st.dataframe(biomarkers_filtered[display_cols], use_container_width=True)
    st.download_button(
        label="Download Filtered Biomarkers (TSV)",
        data=dataframe_to_tsv_bytes(biomarkers_filtered),
        file_name=f"{cohort}_biomarkers_filtered.tsv",
        mime="text/tab-separated-values",
        key=f"download-biom-{cohort}",
    )
    if {"protein_id", "abs_coefficient"}.issubset(biomarkers.columns):
        biomarker_fig = px.bar(
            biomarkers_filtered,
            x="abs_coefficient",
            y="protein_id",
            orientation="h",
            title="Top Biomarker Weights",
        )
        st.plotly_chart(biomarker_fig, use_container_width=True)

st.subheader("WGCNA Modules")
module_assignments = maybe_load_table(PROCESSED_DIR / cohort / "wgcna" / "module_assignments.tsv")
module_traits = maybe_load_indexed_table(PROCESSED_DIR / cohort / "wgcna" / "module_trait_correlations.tsv")
hub_proteins = maybe_load_table(PROCESSED_DIR / cohort / "wgcna" / "hub_proteins.tsv")

if module_assignments is None:
    st.info("Run the WGCNA stage for this cohort to populate network outputs.")
else:
    counts = module_assignments["module_color"].value_counts().rename_axis("module_color").reset_index(name="count")
    module_counts_display = counts.head(wgcna_top_modules)
    module_fig = px.bar(module_counts_display, x="module_color", y="count", title="Top Module Sizes")
    st.plotly_chart(module_fig, use_container_width=True)
    st.dataframe(module_assignments.head(20), use_container_width=True)
    st.download_button(
        label="Download Module Assignments (TSV)",
        data=dataframe_to_tsv_bytes(module_assignments),
        file_name=f"{cohort}_wgcna_module_assignments.tsv",
        mime="text/tab-separated-values",
        key=f"download-wgcna-assignments-{cohort}",
    )

if module_traits is not None:
    # Keep heatmap readable by focusing on module eigengenes and top-variance traits.
    trait_subset = module_traits.copy()
    if trait_subset.shape[1] > wgcna_top_traits:
        top_var_cols = trait_subset.var(axis=0, numeric_only=True).sort_values(ascending=False).head(wgcna_top_traits).index
        trait_subset = trait_subset.loc[:, top_var_cols]
    trait_subset = trait_subset.fillna(0)

    # Hierarchical clustering to reorder rows (modules) and columns (traits)
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import pdist

    def _cluster_order(matrix: pd.DataFrame, axis: int) -> list[int]:
        """Return leaf order from complete-linkage clustering along given axis."""
        data = matrix if axis == 0 else matrix.T
        if data.shape[0] < 2:
            return list(range(data.shape[0]))
        dist = pdist(data.values, metric="euclidean")
        Z = linkage(dist, method="average")
        return list(leaves_list(Z))

    row_order = _cluster_order(trait_subset, axis=0)
    col_order = _cluster_order(trait_subset, axis=1)
    trait_clustered = trait_subset.iloc[row_order, col_order]

    heatmap_fig = px.imshow(
        trait_clustered,
        aspect="auto",
        color_continuous_scale="RdBu",
        color_continuous_midpoint=0.0,
        title="Module-Trait Correlations (clustered)",
    )
    heatmap_fig.update_layout(
        height=max(400, 22 * trait_clustered.shape[0]),
        xaxis={"tickangle": -45, "tickfont": {"size": 9}},
        yaxis={"tickfont": {"size": 9}},
        margin={"l": 120, "b": 180, "t": 60},
    )
    st.plotly_chart(heatmap_fig, use_container_width=True)
    st.download_button(
        label="Download Module-Trait Matrix (TSV)",
        data=trait_subset.to_csv(sep="\t").encode("utf-8"),
        file_name=f"{cohort}_wgcna_module_trait_correlations_filtered.tsv",
        mime="text/tab-separated-values",
        key=f"download-wgcna-traits-{cohort}",
    )

if hub_proteins is not None:
    st.caption("Hub proteins (preview)")
    st.dataframe(hub_proteins.head(40), use_container_width=True)
    st.download_button(
        label="Download Hub Proteins (TSV)",
        data=dataframe_to_tsv_bytes(hub_proteins),
        file_name=f"{cohort}_wgcna_hub_proteins.tsv",
        mime="text/tab-separated-values",
        key=f"download-wgcna-hubs-{cohort}",
    )

st.subheader("Cohort Comparison")
cohorts = ["luad", "brca"]
comparison_rows: list[dict[str, str | int | float]] = []
for cohort_name in cohorts:
    summary_i = load_summary(cohort_name)
    prot = summary_i.get("proteomics_summary", {}) if isinstance(summary_i, dict) else {}
    row: dict[str, str | int | float] = {
        "cohort": cohort_name,
        "proteomics_rows": int(prot.get("rows", 0)),
        "proteomics_columns": int(prot.get("columns", 0)),
        "missing_fraction": float(prot.get("missing_fraction", 0.0)),
    }
    row.update(cohort_de_stats(cohort_name, de_fdr_threshold, de_abs_logfc_threshold))
    row.update(cohort_wgcna_stats(cohort_name))
    row.update(cohort_correlation_stats(cohort_name))
    row.update(cohort_biomarker_stats(cohort_name, biomarker_top_n))
    comparison_rows.append(row)

comparison_df = pd.DataFrame(comparison_rows)
st.dataframe(comparison_df, use_container_width=True)

if not comparison_df.empty:
    compare_fig = px.bar(
        comparison_df,
        x="cohort",
        y=["de_sig", "wgcna_modules", "corr_pairs"],
        barmode="group",
        title="Cross-Cohort Analysis Output Counts",
    )
    st.plotly_chart(compare_fig, use_container_width=True)
    st.download_button(
        label="Download Cohort Comparison (TSV)",
        data=dataframe_to_tsv_bytes(comparison_df),
        file_name="cohort_comparison_summary.tsv",
        mime="text/tab-separated-values",
        key="download-cohort-comparison",
    )

st.subheader("Stage Status")
stages = summary.get("stages", {}) if isinstance(summary, dict) else {}
if not stages:
    st.caption("No stage metadata has been recorded yet.")
else:
    st.json(stages)
