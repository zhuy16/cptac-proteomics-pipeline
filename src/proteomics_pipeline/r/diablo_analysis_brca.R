# DIABLO analysis for BRCA - tumor stage stratification (Stage II/I vs Stage III)
# Selects minimal proteomic features predictive of tumor stage using mixOmics::block.splsda

library(mixOmics)
library(tibble)

cohort <- 'brca'
proteomics_path <- file.path('outputs/processed', cohort, 'diablo/proteomics_matrix.tsv')
clinical_path   <- file.path('outputs/processed', cohort, 'diablo/clinical.tsv')
output_dir      <- file.path('outputs/processed', cohort, 'diablo')
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load data (patients x proteins) ----
proteo <- read.table(proteomics_path, sep='\t', header=TRUE, row.names=1, check.names=FALSE)
clin   <- read.table(clinical_path,   sep='\t', header=TRUE, row.names=1, check.names=FALSE)

# ---- Align samples ----
common <- intersect(rownames(proteo), rownames(clin))
proteo <- proteo[common, ]
clin   <- clin[common, , drop=FALSE]
outcome <- as.factor(clin[, 1])  # 0=early (Stage I/II), 1=advanced (Stage III)
levels(outcome) <- c('EarlyStage', 'AdvancedStage')

# ---- Filter to top 2000 most variable proteins for speed ----
vars <- apply(proteo, 2, var, na.rm=TRUE)
top_feats <- names(sort(vars, decreasing=TRUE))[1:min(2000, ncol(proteo))]
proteo <- proteo[, top_feats]

# ---- DIABLO (single-block sPLS-DA) ----
data_list <- list(proteomics = as.matrix(proteo))
design <- matrix(0, ncol=1, nrow=1)
set.seed(42)
diablo_res <- block.splsda(X=data_list, Y=outcome, design=design, ncomp=2, keepX=list(proteomics=c(20, 20)))

# ---- Extract selected features ----
sel1 <- selectVar(diablo_res, block='proteomics', comp=1)$proteomics
sel2 <- selectVar(diablo_res, block='proteomics', comp=2)$proteomics
sel1$component <- 1; sel2$component <- 2
selected_df <- rbind(sel1, sel2)
selected_df$gene <- sub('_ENSP.*', '', rownames(selected_df))
write.table(selected_df, file=file.path(output_dir, 'diablo_selected_features.tsv'),
            sep='\t', quote=FALSE, row.names=TRUE)

# ---- Sample plot ----
png(file.path(output_dir, 'diablo_sample_plot.png'), width=700, height=600)
plotIndiv(diablo_res, ind.names=FALSE, legend=TRUE, title='BRCA DIABLO: Tumor stage stratification', ellipse=TRUE)
dev.off()

# ---- Variable loading plot ----
png(file.path(output_dir, 'diablo_loading_plot.png'), width=900, height=700)
plotLoadings(diablo_res, comp=1, block='proteomics', contrib='max', method='mean', title='BRCA DIABLO: Top proteomic features (Comp 1)')
dev.off()

# ---- Save model ----
saveRDS(diablo_res, file=file.path(output_dir, 'diablo_model.rds'))

cat('BRCA DIABLO complete. Outputs in', output_dir, '\n')
cat('Selected features:\n')
print(head(selected_df, 20))
