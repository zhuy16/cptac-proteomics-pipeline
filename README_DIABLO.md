# DIABLO integration instructions

This project now supports DIABLO analysis (mixOmics) for minimal, predictive biomarker selection on top of WGCNA findings.

## How to run DIABLO for LUAD or BRCA

1. Ensure you have preprocessed proteomics and clinical data in:
   - outputs/processed/luad/proteomics_matrix.tsv
   - outputs/processed/luad/clinical.tsv
   - outputs/processed/brca/proteomics_matrix.tsv
   - outputs/processed/brca/clinical.tsv

2. Run the DIABLO R script for the desired cohort:

```R
# For LUAD
Rscript src/proteomics_pipeline/r/diablo_analysis.R

# For BRCA
Rscript src/proteomics_pipeline/r/diablo_analysis_brca.R
```

3. Outputs will be saved in:
   - outputs/processed/luad/diablo/
   - outputs/processed/brca/diablo/
   - Includes: diablo_selected_features.tsv, diablo_varplot.png, diablo_model.rds

## What this does
- Selects a minimal set of proteomic features predictive of survival status (can be adapted for other outcomes)
- Plots variable importance for interpretation
- Complements WGCNA by providing a supervised, predictive signature

## Next steps
- Integrate selected DIABLO features into downstream survival or stratification models
- Compare overlap with WGCNA hub proteins for biological insight

---

For multi-omics integration, add more omics blocks to the DIABLO script as needed.
