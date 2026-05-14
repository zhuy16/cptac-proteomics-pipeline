from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from lifelines import CoxPHFitter
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from proteomics_pipeline.analysis.biomarkers import select_top_features
from proteomics_pipeline.analysis.differential_expression import export_differential_expression_inputs
from proteomics_pipeline.analysis.enrichment import rank_proteins
from proteomics_pipeline.analysis.multiomics import protein_rna_correlation
from proteomics_pipeline.analysis.survival import build_survival_table
from proteomics_pipeline.config import DEFAULT_CONFIG, COHORTS, PipelineConfig
from proteomics_pipeline.data_access.cptac_loader import load_cohort_tables
from proteomics_pipeline.preprocessing.assemble_cohort import assemble_loaded_tables
from proteomics_pipeline.preprocessing.normalize import filter_by_missingness, median_center, quantile_normalize, summarize_matrix


def initialize_output_dirs(config: PipelineConfig) -> None:
    directories = [
        config.output_dir,
        config.raw_dir,
        config.interim_dir,
        config.processed_dir,
        config.figures_dir,
        config.dashboard_dir,
    ]
    for directory in directories:
        directory.mkdir(parents=True, exist_ok=True)
    for cohort_name in config.cohorts:
        for parent in directories[1:]:
            (parent / cohort_name).mkdir(parents=True, exist_ok=True)


def _detect_sample_type_column(clinical_frame) -> str | None:
    return next(
        (column for column in clinical_frame.columns if "type_of_analyzed_samples" in str(column)),
        None,
    )


def _write_yaml_config(path: Path, payload: dict[str, object]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
    return path


def _cohort_paths(config: PipelineConfig, cohort_name: str) -> dict[str, Path]:
    return {
        "clinical": config.interim_dir / cohort_name / "clinical.tsv",
        "followup": config.interim_dir / cohort_name / "followup.tsv",
        "transcriptomics": config.interim_dir / cohort_name / "transcriptomics.tsv",
        "proteomics": config.processed_dir / cohort_name / "proteomics_normalized.tsv",
        "de_results": config.processed_dir / cohort_name / "differential_expression_results.tsv",
        "de_design": config.interim_dir / cohort_name / "differential_expression" / "design.tsv",
        "summary": config.dashboard_dir / cohort_name / "summary.json",
    }


def _load_table(path: Path, index_col: int | None = 0) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Required artifact not found: {path}")
    return pd.read_csv(path, sep="\t", index_col=index_col)


def _bh_adjust(pvalues: pd.Series) -> pd.Series:
    clean = pvalues.fillna(1.0).clip(lower=0.0, upper=1.0)
    n = len(clean)
    order = np.argsort(clean.to_numpy())
    ranked = clean.to_numpy()[order]
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return pd.Series(out, index=clean.index)


def derive_de_results_if_missing(cohort_name: str, config: PipelineConfig) -> Path:
    paths = _cohort_paths(config, cohort_name)
    if paths["de_results"].exists():
        return paths["de_results"]

    matrix = _load_table(paths["proteomics"], index_col=0)
    design = _load_table(paths["de_design"], index_col=None)
    design = design.dropna(subset=["sample_id", "sample_type"])
    common = matrix.index.intersection(design["sample_id"])
    if len(common) >= 4:
        matrix = matrix.loc[common]
        design = design.set_index("sample_id").loc[common]
        labels = design["sample_type"].astype(str)
    else:
        labels = _infer_labels_from_sample_id(pd.Series(matrix.index, index=matrix.index))

    tumor_mask = labels.str.contains("tumor", case=False, na=False)
    normal_mask = labels.str.contains("normal", case=False, na=False)
    if tumor_mask.sum() < 2 or normal_mask.sum() < 2:
        inferred = _infer_labels_from_sample_id(pd.Series(matrix.index, index=matrix.index))
        tumor_mask = inferred.str.contains("tumor", case=False, na=False)
        normal_mask = inferred.str.contains("normal", case=False, na=False)
    if tumor_mask.sum() < 2 or normal_mask.sum() < 2:
        raise ValueError("Need at least 2 tumor and 2 normal samples to derive differential results")

    tumor_vals = matrix.loc[tumor_mask]
    normal_vals = matrix.loc[normal_mask]

    logfc = tumor_vals.mean(axis=0) - normal_vals.mean(axis=0)
    pvals = pd.Series(index=matrix.columns, dtype=float)
    for column in matrix.columns:
        pvals[column] = stats.ttest_ind(
            tumor_vals[column],
            normal_vals[column],
            equal_var=False,
            nan_policy="omit",
        ).pvalue
    pvals = pvals.fillna(1.0)
    results = pd.DataFrame(
        {
            "protein_id": matrix.columns,
            "logFC": logfc.values,
            "P.Value": pvals.values,
        }
    )
    results["adj.P.Val"] = _bh_adjust(results["P.Value"])
    paths["de_results"].parent.mkdir(parents=True, exist_ok=True)
    results.sort_values("adj.P.Val").to_csv(paths["de_results"], sep="\t", index=False)
    return paths["de_results"]


def _infer_labels_from_sample_id(sample_ids: pd.Series) -> pd.Series:
    lowered = sample_ids.astype(str).str.lower()
    normal_mask = (
        lowered.str.endswith(".n")
        | lowered.str.contains("normal")
        | lowered.str.startswith("n")
        | lowered.str.match(r"^(11|21|22)br")
    )
    labels = pd.Series("Tumor", index=sample_ids.index)
    labels.loc[normal_mask] = "Normal"
    return labels


def run_enrichment_stage(cohort_name: str, config: PipelineConfig) -> dict[str, object]:
    paths = _cohort_paths(config, cohort_name)
    de_results_path = derive_de_results_if_missing(cohort_name, config)
    de_results = _load_table(de_results_path, index_col=None)

    score_column = "logFC" if "logFC" in de_results.columns else de_results.columns[1]
    ranked = rank_proteins(de_results, score_column)
    ranked_path = config.processed_dir / cohort_name / "enrichment_ranked.tsv"
    ranked.to_csv(ranked_path, sep="\t", header=["score"])

    preview = de_results.sort_values(score_column, ascending=False).head(25)
    preview_path = config.dashboard_dir / cohort_name / "enrichment_preview.tsv"
    preview.to_csv(preview_path, sep="\t", index=False)

    payload = {
        "cohort": cohort_name,
        "ranked_count": int(ranked.shape[0]),
        "ranked_path": str(ranked_path),
        "preview_path": str(preview_path),
    }
    _write_stage_result(paths["summary"], "enrichment", payload)
    return payload


def _select_duration(frame: pd.DataFrame) -> tuple[pd.Series | None, str | None]:
    lowered = {column: str(column).lower() for column in frame.columns}
    last_contact_col = next(
        (
            column
            for column, low in lowered.items()
            if ("date_of_last_contact" in low or "last_contact" in low) and "vital_status" not in low
        ),
        None,
    )
    death_col = next((column for column, low in lowered.items() if "date_of_death" in low), None)

    if last_contact_col and death_col:
        last_contact = pd.to_numeric(frame[last_contact_col], errors="coerce")
        death = pd.to_numeric(frame[death_col], errors="coerce")
        duration = pd.concat([last_contact, death], axis=1).max(axis=1)
        return duration, f"max({last_contact_col},{death_col})"

    if last_contact_col:
        return pd.to_numeric(frame[last_contact_col], errors="coerce"), str(last_contact_col)

    candidate_days = [
        column
        for column, low in lowered.items()
        if "days" in low and "smok" not in low and "cigarette" not in low
    ]
    if candidate_days:
        picked = candidate_days[0]
        return pd.to_numeric(frame[picked], errors="coerce"), str(picked)

    return None, None


def _detect_event_column(frame: pd.DataFrame) -> str | None:
    lowered = {column: str(column).lower() for column in frame.columns}
    return next(
        (
            column
            for column, low in lowered.items()
            if "survival status" in low or "vital_status" in low or "deceased" in low
        ),
        None,
    )


def _event_to_binary(series: pd.Series) -> pd.Series:
    lowered = series.astype(str).str.lower()
    return lowered.map(
        {
            "1": 1,
            "0": 0,
            "true": 1,
            "false": 0,
            "deceased": 1,
            "dead": 1,
            "alive": 0,
            "living": 0,
        }
    ).fillna(pd.to_numeric(series, errors="coerce")).fillna(0).astype(int)


def run_survival_stage(cohort_name: str, config: PipelineConfig) -> dict[str, object]:
    paths = _cohort_paths(config, cohort_name)
    clinical = _load_table(paths["clinical"], index_col=0)
    followup = _load_table(paths["followup"], index_col=0)
    proteomics = _load_table(paths["proteomics"], index_col=0)

    de_results_path = derive_de_results_if_missing(cohort_name, config)
    de_results = _load_table(de_results_path, index_col=None)
    effect_col = "logFC" if "logFC" in de_results.columns else de_results.columns[1]
    top_features = select_top_features(de_results, effect_col, min(config.biomarker_top_n, 15))
    feature_ids = [feature for feature in top_features["protein_id"].tolist() if feature in proteomics.columns]
    if not feature_ids:
        feature_ids = proteomics.var(axis=0).sort_values(ascending=False).head(10).index.tolist()

    features = proteomics[feature_ids]
    survival_table = build_survival_table(clinical, followup, features)
    survival_path = config.processed_dir / cohort_name / "survival_table.tsv"
    survival_table.to_csv(survival_path, sep="\t", index=False)

    duration_series, duration_source = _select_duration(survival_table)
    event_col = _detect_event_column(survival_table)
    status = "skipped"
    cox_summary_path = None
    cox_error = None
    if duration_series is not None and event_col:
        model_table = survival_table[[event_col] + feature_ids].copy()
        model_table["duration"] = duration_series
        model_table = model_table.rename(columns={event_col: "event"})
        model_table["event"] = _event_to_binary(model_table["event"])
        model_table = model_table.dropna()
        if model_table["event"].nunique() > 1 and model_table.shape[0] >= 20:
            try:
                cph = CoxPHFitter()
                cph.fit(model_table, duration_col="duration", event_col="event")
                cox_summary = cph.summary.reset_index().rename(columns={"index": "feature"})
                cox_summary_path = config.processed_dir / cohort_name / "cox_summary.tsv"
                cox_summary.to_csv(cox_summary_path, sep="\t", index=False)
                status = "fitted"
            except Exception as error:  # pragma: no cover - defensive runtime branch
                cox_error = str(error)
                status = "error"

    payload = {
        "cohort": cohort_name,
        "survival_table_path": str(survival_path),
        "cox_status": status,
        "cox_summary_path": str(cox_summary_path) if cox_summary_path else None,
        "cox_error": cox_error,
        "duration_column": duration_source,
        "event_column": event_col,
    }
    _write_stage_result(paths["summary"], "survival", payload)
    return payload


def run_multiomics_stage(cohort_name: str, config: PipelineConfig) -> dict[str, object]:
    paths = _cohort_paths(config, cohort_name)
    proteomics = _load_table(paths["proteomics"], index_col=0)
    transcriptomics = _load_table(paths["transcriptomics"], index_col=0)

    de_results_path = derive_de_results_if_missing(cohort_name, config)
    de_results = _load_table(de_results_path, index_col=None)
    genes = [str(value).split("_")[0] for value in de_results["protein_id"].head(100).tolist()]

    correlations = protein_rna_correlation(proteomics, transcriptomics, genes)
    correlations = correlations.sort_values("correlation", ascending=False)
    output_path = config.processed_dir / cohort_name / "protein_rna_correlations.tsv"
    correlations.to_csv(output_path, sep="\t", index=False)

    payload = {
        "cohort": cohort_name,
        "correlations_path": str(output_path),
        "correlation_rows": int(correlations.shape[0]),
    }
    _write_stage_result(paths["summary"], "multiomics", payload)
    return payload


def run_biomarkers_stage(cohort_name: str, config: PipelineConfig) -> dict[str, object]:
    paths = _cohort_paths(config, cohort_name)
    matrix = _load_table(paths["proteomics"], index_col=0)
    design = _load_table(paths["de_design"], index_col=None)
    design = design[design["sample_type"].isin(["Tumor", "Normal"])].copy()

    common = matrix.index.intersection(design["sample_id"])
    if len(common) >= 20:
        matrix = matrix.loc[common]
        design = design.set_index("sample_id").loc[common]
        y = design["sample_type"].eq("Tumor").astype(int)
    else:
        inferred = _infer_labels_from_sample_id(pd.Series(matrix.index, index=matrix.index))
        y = inferred.eq("Tumor").astype(int)

    if y.nunique() < 2 or y.shape[0] < 20:
        raise ValueError("Need at least 20 samples with both classes for biomarker modeling")

    matrix = matrix.fillna(matrix.median(axis=0))
    model = Pipeline(
        steps=[
            ("scaler", StandardScaler(with_mean=True, with_std=True)),
            ("logit", LogisticRegression(solver="saga", l1_ratio=1.0, C=0.2, max_iter=8000, tol=1e-3)),
        ]
    )
    model.fit(matrix, y)

    coef = model.named_steps["logit"].coef_[0]
    biomarker_table = pd.DataFrame({"protein_id": matrix.columns, "coefficient": coef})
    biomarker_table["abs_coefficient"] = biomarker_table["coefficient"].abs()
    biomarker_table = biomarker_table.sort_values("abs_coefficient", ascending=False).head(config.biomarker_top_n)

    output_path = config.processed_dir / cohort_name / "biomarkers.tsv"
    biomarker_table.to_csv(output_path, sep="\t", index=False)
    payload = {
        "cohort": cohort_name,
        "biomarkers_path": str(output_path),
        "biomarker_count": int(biomarker_table.shape[0]),
    }
    _write_stage_result(paths["summary"], "biomarkers", payload)
    return payload


def _write_stage_result(summary_path: Path, stage: str, payload: dict[str, object]) -> None:
    if summary_path.exists():
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
    else:
        summary = {}
    summary.setdefault("stages", {})[stage] = payload
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")


def assemble_cohort_artifacts(cohort_name: str, config: PipelineConfig) -> dict[str, object]:
    loaded = load_cohort_tables(cohort_name)
    assembled = assemble_loaded_tables(loaded)

    filtered_proteomics = filter_by_missingness(assembled.proteomics, config.max_missing_fraction)
    normalized_proteomics = median_center(filtered_proteomics)
    if config.enable_quantile_normalization:
        normalized_proteomics = quantile_normalize(normalized_proteomics)

    cohort_interim_dir = config.interim_dir / cohort_name
    cohort_processed_dir = config.processed_dir / cohort_name
    cohort_dashboard_dir = config.dashboard_dir / cohort_name
    cohort_interim_dir.mkdir(parents=True, exist_ok=True)
    cohort_processed_dir.mkdir(parents=True, exist_ok=True)
    cohort_dashboard_dir.mkdir(parents=True, exist_ok=True)

    assembled.clinical.to_csv(cohort_interim_dir / "clinical.tsv", sep="\t")
    assembled.followup.to_csv(cohort_interim_dir / "followup.tsv", sep="\t")
    assembled.transcriptomics.to_csv(cohort_interim_dir / "transcriptomics.tsv", sep="\t")
    assembled.somatic_mutation.to_csv(cohort_interim_dir / "somatic_mutation.tsv", sep="\t")
    normalized_proteomics.to_csv(cohort_processed_dir / "proteomics_normalized.tsv", sep="\t")

    sample_type_column = _detect_sample_type_column(assembled.clinical)
    de_config_path = None
    wgcna_config_path = None
    if sample_type_column is not None:
        design = assembled.clinical.reset_index()[[assembled.clinical.index.name or "index", sample_type_column]].rename(
            columns={assembled.clinical.index.name or "index": "sample_id", sample_type_column: "sample_type"}
        )
        de_matrix_path, de_design_path = export_differential_expression_inputs(
            normalized_proteomics,
            design,
            cohort_interim_dir / "differential_expression",
        )
        de_config_path = _write_yaml_config(
            cohort_interim_dir / "differential_expression" / "config.yml",
            {
                "cohort": cohort_name,
                "matrix_path": str(de_matrix_path),
                "design_path": str(de_design_path),
                "output_path": str(cohort_processed_dir / "differential_expression_results.tsv"),
                "sample_type_column": "sample_type",
                "tumor_label": "Tumor",
            },
        )
        wgcna_config_path = _write_yaml_config(
            cohort_interim_dir / "wgcna" / "config.yml",
            {
                "cohort": cohort_name,
                "matrix_path": str(cohort_processed_dir / "proteomics_normalized.tsv"),
                "trait_table_path": str(cohort_interim_dir / "clinical.tsv"),
                "output_dir": str(cohort_processed_dir / "wgcna"),
                "soft_power": config.wgcna_soft_power,
                "sample_type_column": sample_type_column,
            },
        )

    summary = {
        "cohort": cohort_name,
        "clinical_rows": assembled.clinical.shape[0],
        "proteomics_summary": summarize_matrix(normalized_proteomics),
        "transcriptomics_rows": assembled.transcriptomics.shape[0],
        "mutation_rows": assembled.somatic_mutation.shape[0],
        "artifacts": {
            "clinical": str(cohort_interim_dir / "clinical.tsv"),
            "followup": str(cohort_interim_dir / "followup.tsv"),
            "transcriptomics": str(cohort_interim_dir / "transcriptomics.tsv"),
            "somatic_mutation": str(cohort_interim_dir / "somatic_mutation.tsv"),
            "proteomics_normalized": str(cohort_processed_dir / "proteomics_normalized.tsv"),
            "differential_expression_config": str(de_config_path) if de_config_path else None,
            "wgcna_config": str(wgcna_config_path) if wgcna_config_path else None,
        },
    }
    summary_path = cohort_dashboard_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Proteomics pipeline for CPTAC LUAD and BRCA")
    subparsers = parser.add_subparsers(dest="command", required=True)

    subparsers.add_parser("init", help="Create output directories for all configured cohorts")

    assemble_parser = subparsers.add_parser("assemble", help="Download and harmonize a cohort")
    assemble_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    de_parser = subparsers.add_parser("run-de", help="Run config-driven differential expression for a cohort")
    de_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    wgcna_parser = subparsers.add_parser("run-wgcna", help="Run config-driven WGCNA for a cohort")
    wgcna_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    enrichment_parser = subparsers.add_parser("run-enrichment", help="Build ranked enrichment inputs from DE results")
    enrichment_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    survival_parser = subparsers.add_parser("run-survival", help="Generate survival-ready outputs and optional Cox summary")
    survival_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    multiomics_parser = subparsers.add_parser("run-multiomics", help="Generate protein-RNA correlation outputs")
    multiomics_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    biomarkers_parser = subparsers.add_parser("run-biomarkers", help="Train a basic biomarker model and export top proteins")
    biomarkers_parser.add_argument("--cohort", choices=sorted(COHORTS), required=True)

    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    config = DEFAULT_CONFIG

    if args.command == "init":
        initialize_output_dirs(config)
        print(f"Initialized outputs under {config.output_dir}")
        return

    if args.command == "assemble":
        initialize_output_dirs(config)
        summary = assemble_cohort_artifacts(args.cohort, config)
        print(json.dumps(summary, indent=2))
        return

    if args.command == "run-de":
        config_path = config.interim_dir / args.cohort / "differential_expression" / "config.yml"
        script_path = config.root_dir / "src" / "proteomics_pipeline" / "r" / "differential_expression_limma_deqms.R"
        result = run_r_script(script_path, config_path)
        print(result.stdout)
        return

    if args.command == "run-wgcna":
        config_path = config.interim_dir / args.cohort / "wgcna" / "config.yml"
        script_path = config.root_dir / "src" / "proteomics_pipeline" / "r" / "wgcna_modules.R"
        result = run_r_script(script_path, config_path)
        print(result.stdout)
        return

    if args.command == "run-enrichment":
        payload = run_enrichment_stage(args.cohort, config)
        print(json.dumps(payload, indent=2))
        return

    if args.command == "run-survival":
        payload = run_survival_stage(args.cohort, config)
        print(json.dumps(payload, indent=2))
        return

    if args.command == "run-multiomics":
        payload = run_multiomics_stage(args.cohort, config)
        print(json.dumps(payload, indent=2))
        return

    if args.command == "run-biomarkers":
        payload = run_biomarkers_stage(args.cohort, config)
        print(json.dumps(payload, indent=2))
        return

    raise ValueError(f"Unknown command: {args.command}")


def run_r_script(script_path: Path, config_path: Path):
    from proteomics_pipeline.analysis.differential_expression import run_differential_expression

    if not config_path.exists():
        raise FileNotFoundError(f"Expected config at {config_path}. Run the assemble step first.")
    return run_differential_expression(script_path, config_path)


if __name__ == "__main__":
    main()
