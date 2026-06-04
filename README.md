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

**BRCA** — insufficient mortality events (both p=0.15, n.s.; endpoint is tumour stage)

![BRCA DIABLO KM](outputs/figures/brca_diablo_km_comparison.png)

#### Biological interpretation of top predictive features

Both cohorts use **proteomics only** (single-modality `block.splsda`). DIABLO selects 20 proteins per component; patients are stratified at the median Component 1 score.

**LUAD — survival signature (top Component 1 proteins)**

| Protein | Role | Direction |
|---|---|---|
| AKR1B10 | Oxidative-stress detox (aldo-keto reductase) | Poor survival |
| TIMP1 | ECM / microenvironment remodelling; pro-survival PI3K/Akt signalling via CD63 | Poor survival |
| ERO1A | ER hypoxia-response oxidoreductase; activates HIF-1α-driven angiogenesis | Poor survival |
| G6PD | Pentose phosphate pathway; NADPH supply for reductive biosynthesis under hypoxia | Poor survival |
| CBR3 | Lipid-aldehyde detox; drives anthracycline resistance in NSCLC | Poor survival |
| KRT17 | Basal-like keratin; activates mTOR/S6K1 and marks aggressive proliferative phenotype | Poor survival |
| ALDH3A1 | Cancer stem-cell aldehyde detox; linked to chemotherapy resistance | Poor survival |
| F3 | Tissue factor; activates PAR2-VEGF-A angiogenic signalling on tumour cell surface | Poor survival |
| CTSH | Alveolar differentiation protease; marks better-differentiated, lower-risk tumours | Good survival |

*Convergent theme: metabolic stress adaptation + ECM remodelling + ER proteostasis — a coordinated hypoxia-survival programme.*

**BRCA — tumour-stage signature (top Component 1 proteins)**

| Protein | Role | Direction |
|---|---|---|
| BCL2 | Anti-apoptotic; blocks intrinsic apoptosis pathway | Advanced (Stage III) |
| IGKV / IGHV chains | Tumour-infiltrating B-cell (TIL-B) immune signature | Advanced (Stage III) |
| IL6ST (gp130) | JAK-STAT3 / PI3K-Akt via IL-6 family cytokines; drives EMT | Advanced (Stage III) |
| CBX2 | Polycomb PRC1; epigenetically silences BRCA1, CDKN2A in aggressive disease | Advanced (Stage III) |
| SARDH | One-carbon / sarcosine metabolism; elevated in highly proliferative tumours | Advanced (Stage III) |
| NAT1 | Luminal A (ER+) oestrogen-metabolism marker | Early (Stage I/II) |
| SCUBE2 | Hedgehog/Wnt co-receptor; loss marks metastatic potential | Early (Stage I/II) |
| ACSL1 | Long-chain fatty acid β-oxidation; intact mitochondrial metabolism in luminal A | Early (Stage I/II) |
| RASAL1 | RAS-GAP tumour suppressor; silenced by methylation as disease advances | Early (Stage I/II) |
| PHGDH | Serine biosynthesis (chr1p12 amplicon); metabolic reprogramming in ER-negative tumours | Early (Stage I/II) |

*Convergent theme: immune infiltration expansion + polycomb-driven epigenetic silencing + metabolic shift from oxidative phosphorylation to one-carbon metabolism as breast tumours progress to Stage III.*

> Full literature-grounded discussion: [reports/pipeline_results_report.md](reports/pipeline_results_report.md)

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
