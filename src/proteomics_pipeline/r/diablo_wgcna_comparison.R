# =============================================================================
# Comparative DIABLO analysis:
#   Strategy A — top 2000 most variable proteins (independent of WGCNA)
#   Strategy B — WGCNA-informed: proteins from top outcome-correlated modules
#
# Evaluates both by Kaplan-Meier survival curves using DIABLO Comp 1 scores.
# Runs for LUAD (survival outcome) and BRCA (overall survival, with stage labels).
# =============================================================================

library(mixOmics)
library(survival)

run_diablo_km <- function(cohort, outcome_col, surv_days_col, surv_status_col,
                          wgcna_trait_col, n_top_modules=10, n_keep=20,
                          outcome_labels=NULL) {

  base       <- file.path('outputs/processed', cohort)
  diablo_dir <- file.path(base, 'diablo')
  wgcna_dir  <- file.path(base, 'wgcna')

  # ---- Load proteomics + clinical (DIABLO input) ----
  proteo     <- read.table(file.path(diablo_dir, 'proteomics_matrix.tsv'),
                           sep='\t', header=TRUE, row.names=1, check.names=FALSE)
  clin       <- read.table(file.path(diablo_dir, 'clinical.tsv'),
                           sep='\t', header=TRUE, row.names=1, check.names=FALSE)
  surv_table <- read.table(file.path(base, 'survival_table.tsv'),
                           sep='\t', header=TRUE, row.names=1, check.names=FALSE)

  # ---- WGCNA files ----
  mod_assign <- read.table(file.path(wgcna_dir, 'module_assignments.tsv'),
                           sep='\t', header=TRUE, check.names=FALSE)
  mod_trait  <- read.table(file.path(wgcna_dir, 'module_trait_correlations.tsv'),
                           sep='\t', header=TRUE, row.names=1, check.names=FALSE)

  # ---- Align patients ----
  common <- Reduce(intersect, list(rownames(proteo), rownames(clin),
                                   rownames(surv_table)))
  proteo     <- proteo[common, ]
  clin       <- clin[common, , drop=FALSE]
  surv_table <- surv_table[common, ]
  outcome    <- as.factor(clin[, outcome_col])
  if (!is.null(outcome_labels)) levels(outcome) <- outcome_labels

  os_days   <- as.numeric(surv_table[, surv_days_col])
  os_status <- as.numeric(surv_table[, surv_status_col])
  # Remove patients with missing survival
  valid <- !is.na(os_days) & !is.na(os_status) & !is.na(as.numeric(as.character(outcome)))
  cat(sprintf('\n[%s] %d patients with complete data\n', toupper(cohort), sum(valid)))

  proteo_v    <- proteo[valid, ]
  outcome_v   <- outcome[valid]
  os_days_v   <- os_days[valid]
  os_status_v <- os_status[valid]

  # ==========================================================================
  # Strategy A: top 2000 most variable proteins
  # ==========================================================================
  vars_all  <- apply(proteo_v, 2, var, na.rm=TRUE)
  feats_A   <- names(sort(vars_all, decreasing=TRUE))[1:min(2000, ncol(proteo_v))]
  X_A       <- list(proteomics = as.matrix(proteo_v[, feats_A]))

  # ==========================================================================
  # Strategy B: WGCNA-informed — proteins from top outcome-correlated modules
  # ==========================================================================
  # Find the trait column in module_trait (R replaces special chars with dots)
  mt_col <- wgcna_trait_col
  if (!mt_col %in% colnames(mod_trait)) {
    # Try fuzzy match (R may have sanitized column names)
    pattern <- gsub('[^A-Za-z0-9]', '.', mt_col)
    matches <- grep(pattern, colnames(mod_trait), value=TRUE)
    if (length(matches) > 0) mt_col <- matches[1]
    else {
      # Last resort: pick column with "Survival.status" or "survival"
      matches <- grep('Survival.status|survival.status', colnames(mod_trait),
                      ignore.case=TRUE, value=TRUE)
      if (length(matches) > 0) mt_col <- matches[1]
    }
  }
  cat(sprintf('[%s] Using module-trait column: %s\n', toupper(cohort), mt_col))

  mod_cors    <- abs(as.numeric(mod_trait[, mt_col]))
  names(mod_cors) <- rownames(mod_trait)
  top_mods    <- names(sort(mod_cors, decreasing=TRUE))[1:n_top_modules]
  # strip 'ME' prefix to get color
  top_colors  <- sub('^ME', '', top_mods)
  cat(sprintf('[%s] Top WGCNA modules: %s\n', toupper(cohort), paste(top_colors, collapse=', ')))

  wgcna_feats <- mod_assign$protein_id[mod_assign$module_color %in% top_colors]
  wgcna_feats <- intersect(wgcna_feats, colnames(proteo_v))
  cat(sprintf('[%s] Strategy B candidate proteins from WGCNA: %d\n',
              toupper(cohort), length(wgcna_feats)))

  # Within WGCNA features, still pick most variable (cap at 2000)
  if (length(wgcna_feats) > 2000) {
    vars_w   <- apply(proteo_v[, wgcna_feats], 2, var, na.rm=TRUE)
    wgcna_feats <- names(sort(vars_w, decreasing=TRUE))[1:2000]
  }
  X_B <- list(proteomics = as.matrix(proteo_v[, wgcna_feats]))

  # ==========================================================================
  # Run DIABLO for both strategies
  # ==========================================================================
  design_1x1 <- matrix(0, 1, 1)
  keepX_val  <- list(proteomics = c(n_keep, n_keep))

  set.seed(42)
  cat(sprintf('[%s] Running Strategy A DIABLO...\n', toupper(cohort)))
  diablo_A <- block.splsda(X=X_A, Y=outcome_v, design=design_1x1,
                            ncomp=2, keepX=keepX_val)

  set.seed(42)
  cat(sprintf('[%s] Running Strategy B DIABLO (WGCNA-informed)...\n', toupper(cohort)))
  diablo_B <- block.splsda(X=X_B, Y=outcome_v, design=design_1x1,
                            ncomp=2, keepX=keepX_val)

  # ==========================================================================
  # Extract Comp 1 scores and split patients by median
  # ==========================================================================
  scores_A <- diablo_A$variates$proteomics[, 1]
  scores_B <- diablo_B$variates$proteomics[, 1]

  group_A  <- ifelse(scores_A >= median(scores_A), 'High', 'Low')
  group_B  <- ifelse(scores_B >= median(scores_B), 'High', 'Low')

  # ==========================================================================
  # Save selected features
  # ==========================================================================
  sel_A <- selectVar(diablo_A, block='proteomics', comp=1)$proteomics
  sel_A$gene <- sub('_ENSP.*', '', rownames(sel_A))
  sel_A$strategy <- 'A_variable'

  sel_B <- selectVar(diablo_B, block='proteomics', comp=1)$proteomics
  sel_B$gene <- sub('_ENSP.*', '', rownames(sel_B))
  sel_B$strategy <- 'B_wgcna'

  write.table(rbind(sel_A, sel_B),
              file=file.path(diablo_dir, 'diablo_comparison_features.tsv'),
              sep='\t', quote=FALSE, row.names=TRUE)

  # How many features overlap?
  overlap <- intersect(rownames(sel_A), rownames(sel_B))
  cat(sprintf('[%s] Feature overlap A∩B: %d / %d\n',
              toupper(cohort), length(overlap), n_keep))

  # ==========================================================================
  # Save scores + survival data for KM plotting in Python
  # ==========================================================================
  score_df <- data.frame(
    row.names  = names(scores_A),
    score_A    = as.numeric(scores_A),
    score_B    = as.numeric(scores_B),
    group_A    = group_A,
    group_B    = group_B,
    os_days    = os_days_v,
    os_status  = os_status_v,
    outcome    = as.character(outcome_v)
  )
  write.table(score_df,
              file=file.path(diablo_dir, 'diablo_scores_comparison.tsv'),
              sep='\t', quote=FALSE, row.names=TRUE)
  cat(sprintf('[%s] Scores saved to diablo_scores_comparison.tsv\n', toupper(cohort)))

  # Log-rank p-values (base R)
  lr_A <- survdiff(Surv(os_days_v, os_status_v) ~ group_A)
  lr_B <- survdiff(Surv(os_days_v, os_status_v) ~ group_B)
  p_A  <- 1 - pchisq(lr_A$chisq, df=1)
  p_B  <- 1 - pchisq(lr_B$chisq, df=1)
  cat(sprintf('[%s] Log-rank p: Strategy A = %.4f  |  Strategy B (WGCNA) = %.4f\n',
              toupper(cohort), p_A, p_B))

  invisible(list(scores=score_df, p_A=p_A, p_B=p_B))
}

# ==============================================================================
# LUAD — survival outcome
# ==============================================================================
luad <- run_diablo_km(
  cohort           = 'luad',
  outcome_col      = 1,   # 'Survival status (1, dead; 0, alive)'
  surv_days_col    = 'Overall survival, days',
  surv_status_col  = 'Survival status (1, dead; 0, alive)',
  wgcna_trait_col  = 'Survival status (1, dead; 0, alive)',
  n_top_modules    = 10,
  n_keep           = 20
)

# ==============================================================================
# BRCA — use overall survival (not stage) for fair KM comparison
# ==============================================================================
brca <- run_diablo_km(
  cohort           = 'brca',
  outcome_col      = 1,   # tumor_stage_binary (0=early, 1=advanced)
  surv_days_col    = 'Overall survival, days',
  surv_status_col  = 'Survival status (1, dead; 0, alive)',
  wgcna_trait_col  = 'Survival status (1, dead; 0, alive)',
  n_top_modules    = 10,
  n_keep           = 20
)

cat('\nDone. KM comparison plots saved to outputs/figures/\n')
