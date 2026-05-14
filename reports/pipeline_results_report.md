# Proteomics Pipeline Results Report

## Visual Summary

### Differential Expression

#### LUAD Volcano Plot
![LUAD Volcano](../outputs/figures/luad_volcano.png)
*Most proteins do not reach significance; only 10 DE hits at adj.P.Val < 0.05. LUAD shows a modest differential signal under standard cutoffs. Dark green labels mark the top WGCNA hub protein from each module — their spread across the volcano illustrates that hub proteins are not necessarily the strongest DE hits, reinforcing that co-expression network structure and differential expression capture complementary biology.*

#### BRCA Volcano Plot
![BRCA Volcano](../outputs/figures/brca_volcano.png)
*BRCA displays a much stronger differential signal, with 300 proteins significant at adj.P.Val < 0.05 and 724 at adj.P.Val < 0.10. The large number of DE hits reflects the biological heterogeneity between early and advanced tumour stages in the CPTAC BRCA cohort.*

### WGCNA Co-expression Modules

#### LUAD Module-Trait Correlations
![LUAD WGCNA Heatmap](../outputs/figures/luad_wgcna_heatmap.png)
*37 WGCNA modules in LUAD with moderate trait correlations. Several modules show coordinated correlation with overall survival, age, and tumour stage, pointing to biological processes (e.g. immune infiltration, metabolic reprogramming) that associate with clinical outcomes.*

#### BRCA Module-Trait Correlations
![BRCA WGCNA Heatmap](../outputs/figures/brca_wgcna_heatmap.png)
*34 WGCNA modules in BRCA with a complex module-trait landscape. Modules correlated with tumour stage and PAM50 subtype support use of stage-informed DIABLO stratification in this cohort.*

---

Date: 2026-04-28
Workspace: Proteomics_example

## 1) What was done

The pipeline was implemented and executed for two CPTAC cohorts:
- LUAD
- BRCA

Completed analysis stages:
- Data assembly and preprocessing
- Differential expression (R: limma + DEqMS)
- WGCNA module discovery (R)
- Enrichment ranking preview
- Survival table extraction
- Protein-RNA correlation profiling
- Biomarker feature selection
- Streamlit dashboard with filtering, export, and cohort comparison

## 2) Key output inventory

Per-cohort outputs are available under:
- outputs/processed/luad
- outputs/processed/brca
- outputs/dashboard/luad
- outputs/dashboard/brca

Main files used for interpretation:
- differential_expression_results.tsv
- wgcna/module_assignments.tsv
- wgcna/module_trait_correlations.tsv
- protein_rna_correlations.tsv
- biomarkers.tsv
- enrichment_preview.tsv
- summary.json

## 3) Quantitative summary

### Cohort-level dataset stats

| Cohort | Clinical rows | Proteomics rows | Proteomics cols | Missing fraction |
|---|---:|---:|---:|---:|
| LUAD | 111 | 213 | 10073 | 0.0249 |
| BRCA | 134 | 125 | 9555 | 0.0221 |

### Differential expression overview

Thresholds shown below are computed from adj.P.Val in differential_expression_results.tsv.

| Cohort | DE hits adj.P.Val < 0.05 | DE hits adj.P.Val < 0.10 |
|---|---:|---:|
| LUAD | 10 | 30 |
| BRCA | 300 | 724 |

### WGCNA overview

| Cohort | Distinct modules | Largest module size |
|---|---:|---:|
| LUAD | 37 | 1364 |
| BRCA | 34 | 814 |

### Protein-RNA correlation snapshot

| Cohort | Top absolute correlation gene | Max |r| |
|---|---|---:|
| LUAD | HMGB3 | 0.893962 |
| BRCA | SRCIN1 | 0.820490 |

## 4) Sample result views

### LUAD DE top entries (head)

| protein_id | logFC | adj.P.Val |
|---|---:|---:|
| SLC6A14_ENSP00000470801.1 | 1.1942 | 0.0901 |
| TM6SF1_ENSP00000317000.9 | -0.5993 | 0.0901 |
| DCAF16_ENSP00000371682.1 | 0.4229 | 0.0982 |

### BRCA DE top entries (head)

| protein_id | logFC | adj.P.Val |
|---|---:|---:|
| CNBP_ENSP00000399488.2 | 0.6423 | 0.0034 |
| ARPIN_ENSP00000350075.5 | 0.9061 | 0.0071 |
| USP29_ENSP00000254181.3 | -1.1156 | 0.0071 |

### WGCNA module assignment preview

LUAD examples:
- ARF5_ENSP00000000233.5 -> white
- M6PR_ENSP00000000412.3 -> lightgreen
- FUCA2_ENSP00000002165.5 -> turquoise

BRCA examples:
- ARF5_ENSP00000000233.5 -> cyan
- M6PR_ENSP00000000412.3 -> blue
- FUCA2_ENSP00000002165.5 -> red

### Biomarker preview (BRCA)

Top weighted examples include:
- SRCIN1_ENSP00000483931.1 (abs coefficient 0.1733)
- IGHV3-38_ENSP00000375027.2 (0.1147)
- CNBP_ENSP00000422110.1 (0.1119)

## 5) Interpretation and conclusions

1. Pipeline execution is successful end-to-end for LUAD and BRCA with all major artifacts produced.
2. BRCA currently shows stronger differential signal than LUAD under standard adjusted p-value cutoffs.
3. Network structure is rich in both cohorts (34-37 modules), indicating usable co-expression organization for downstream biology.
4. Multi-omics integration found high-correlation protein-RNA pairs in both cohorts, supporting biologically coherent signal.
5. Survival modeling status differs by cohort in current outputs: LUAD has fitted Cox summary, BRCA is currently marked skipped in summary metadata.

## 6) Practical next decisions

1. Prioritize BRCA DE candidates for pathway-level and target shortlist review.
2. For LUAD, consider threshold tuning or subgrouping to improve effect detectability.
3. Examine top WGCNA modules and hub proteins jointly with DE hits to nominate robust biomarkers.
4. Re-run or extend survival modeling for BRCA if additional event information is available.

## 7) How to inspect interactively

- Streamlit dashboard: http://localhost:8501
- Notebook report: notebooks/pipeline_results_walkthrough.ipynb

## DIABLO: Minimal Predictive Biomarker Signatures

DIABLO (mixOmics) is applied on top of WGCNA to select the smallest set of proteins that best predict clinical outcome. This moves from network-based exploration to supervised, interpretable signatures for patient stratification. Two strategies are compared head-to-head.

Outputs: `outputs/processed/luad/diablo/` and `outputs/processed/brca/diablo/`. Run instructions: [README_DIABLO.md](../README_DIABLO.md).

### Strategy Comparison

| Strategy | Feature pool | Feature count | Goal |
|---|---|---|---|
| **A** — top variable | Top 2000 most variable proteins (proteome-wide) | 2000 | Data-driven, maximise discriminative power |
| **B** — WGCNA-informed | Proteins in top 10 WGCNA modules (by \|corr with survival\|), then top 2000 most variable within those | ≤ 2000 | Hypothesis-driven, biologically coherent |

Both strategies use `keepX = 20` features per component, 2 DIABLO components. Patients are split at the Component 1 score median (High vs Low risk) for KM curves.

---

### LUAD — Survival Stratification

![LUAD DIABLO KM Comparison](../outputs/figures/luad_diablo_km_comparison.png)

*Both strategies significantly stratify LUAD patients by overall survival. **Strategy A** (p=0.0002) achieves stronger separation than **Strategy B** (p=0.0041), indicating that the most informative survival proteins are distributed broadly across the proteome rather than exclusively within WGCNA modules. WGCNA-informed DIABLO still delivers a highly significant result with biologically grounded features.*

**LUAD DIABLO sample separation (Strategy A)**

![LUAD DIABLO Sample Plot](../outputs/figures/luad_diablo_sample.png)
*DIABLO separates LUAD patients by survival outcome (alive=0 vs dead=1) using only 20 proteins per component.*

**LUAD DIABLO top protein loadings — Component 1 (Strategy A)**

![LUAD DIABLO Loading Plot](../outputs/figures/luad_diablo_loading.png)

*Top survival-predictive proteins in LUAD:*
- **AKR1B10** (aldose reductase) — oxidative stress adaptation; elevated in poor-survival tumours
- **TIMP1** (MMP inhibitor) — tumour microenvironment remodelling; high expression marks aggressive disease
- **ERO1A** (ER oxidoreductase) — hypoxia response and protein folding stress
- **G6PD** (pentose phosphate pathway) — metabolic reprogramming; fuels biosynthesis under hypoxia
- **CTSH** (cathepsin H, lysosomal protease) — the sole feature enriched in survivors; possible tumour-suppressive role

*Together these point to a metabolic + ECM-remodelling signature dominating LUAD survival.*

---

### BRCA — Survival Stratification

![BRCA DIABLO KM Comparison](../outputs/figures/brca_diablo_km_comparison.png)

*BRCA has only 2 mortality events among ~100 patients — overall survival is insufficient as a KM endpoint and both strategies yield p=0.15 (n.s.). This is expected: CPTAC BRCA is an early-stage, low-mortality cohort. The BRCA DIABLO model is most meaningful for **tumour stage stratification** (see loading plots below), not for survival KM curves.*

**BRCA DIABLO sample separation (Strategy A, stage outcome)**

![BRCA DIABLO Sample Plot](../outputs/figures/brca_diablo_sample.png)
*DIABLO separates BRCA patients by tumour stage (Stage I/II = EarlyStage vs Stage III = AdvancedStage).*

**BRCA DIABLO top protein loadings — Component 1 (Strategy A)**

![BRCA DIABLO Loading Plot](../outputs/figures/brca_diablo_loading.png)

*Top stage-predictive proteins in BRCA:*
- **BCL2** (anti-apoptotic) — enriched in advanced stage; anti-apoptosis drives progression
- **IGKV / IGHV** (immunoglobulin chains) — immune infiltration signature in advanced tumours
- **IL6ST** (gp130 / IL-6 signalling co-receptor) — marks advanced stage; IL-6 pathway promotes EMT
- **ACSL1** (fatty acid metabolism) — enriched in early-stage tumours
- **FAM83B** (EGFR/KRAS signalling activator) — enriched in early-stage; downstream oncogene

---

### Results Table

| Cohort | Strategy A (variable) | Strategy B (WGCNA) | Better strategy |
|---|---|---|---|
| LUAD | **p = 0.0002** | p = 0.0041 | Strategy A (broader proteome) |
| BRCA | p = 0.1463 (n.s.) | p = 0.1463 (n.s.) | Insufficient events for KM |

Zero feature overlap between Strategy A and Strategy B in both cohorts.

---

### Key Analytic Insight — Hierarchical Design Does Not Always Increase Power

It is counter-intuitive but well-established that pre-filtering DIABLO with WGCNA modules can *reduce* rather than improve predictive performance. Four reasons:

1. **WGCNA modules capture covariance, not outcome.** Modules are built to explain shared variance across proteins; the proteins most predictive of survival may not co-vary tightly with others and therefore never form a module.

2. **Pre-filtering introduces selection bias.** Restricting DIABLO to module members removes "outlier" proteins that are individually strong predictors but belong to no dominant network — precisely the features that discriminate clinical outcomes best.

3. **Zero feature overlap confirms complementary biology.** Strategy A selected metabolic enzymes (AKR1B10, G6PD, ERO1A) and ECM proteins (TIMP1, LAMA3) — individually potent survival signals that are too sparse to form a WGCNA module. Strategy B recovered hub proteins representing coherent module behaviour, which is more interpretable but less discriminative for a single clinical endpoint.

4. **General principle:** Sequential/hierarchical filtering improves *biological interpretability* and *hypothesis coherence*, not necessarily *predictive power*. WGCNA → DIABLO is a valid hypothesis-driven approach; data-driven DIABLO on the full proteome is the stronger discriminator when the goal is prediction rather than biological explanation.
