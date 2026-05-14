# Proteomics Pipeline — CPTAC LUAD & BRCA

Multi-cohort proteomics pipeline: differential expression → WGCNA co-expression modules → DIABLO supervised biomarker selection. See [reports/pipeline_results_report.md](reports/pipeline_results_report.md) for full results and interpretation.

---

## Quick Results

### Differential Expression

**LUAD** — 10 significant proteins (adj.P < 0.05)

![LUAD Volcano](outputs/figures/luad_volcano.png)

**BRCA** — 300 significant proteins (adj.P < 0.05)

![BRCA Volcano](outputs/figures/brca_volcano.png)

### WGCNA Co-expression Modules

**LUAD** — 37 modules

![LUAD WGCNA Heatmap](outputs/figures/luad_wgcna_heatmap.png)

**BRCA** — 34 modules

![BRCA WGCNA Heatmap](outputs/figures/brca_wgcna_heatmap.png)

### DIABLO Survival Stratification

**LUAD** — Strategy A p=0.0002, Strategy B p=0.0041

![LUAD DIABLO KM](outputs/figures/luad_diablo_km_comparison.png)

**BRCA** — insufficient mortality events (both p=0.15, n.s.)

![BRCA DIABLO KM](outputs/figures/brca_diablo_km_comparison.png)

---

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e .[dev]
```

R packages required: `limma`, `DEqMS`, `WGCNA`, `yaml`, `mixOmics`

## CLI

```bash
proteomics-pipeline init
proteomics-pipeline assemble --cohort luad
proteomics-pipeline run-de --cohort luad
proteomics-pipeline run-wgcna --cohort luad
proteomics-pipeline run-enrichment --cohort luad
proteomics-pipeline run-survival --cohort luad
proteomics-pipeline run-multiomics --cohort luad
proteomics-pipeline run-biomarkers --cohort luad
```

## Dashboard

```bash
streamlit run app/streamlit_app.py
```
