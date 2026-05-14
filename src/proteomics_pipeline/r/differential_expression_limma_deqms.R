args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Expected a YAML config path")
}

config_path <- args[[1]]
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required")
}
if (!requireNamespace("limma", quietly = TRUE)) {
  stop("Package 'limma' is required")
}
if (!requireNamespace("DEqMS", quietly = TRUE)) {
  stop("Package 'DEqMS' is required")
}

config <- yaml::read_yaml(config_path)

matrix_df <- read.delim(config$matrix_path, row.names = 1, check.names = FALSE)
design_df <- read.delim(config$design_path, check.names = FALSE)

shared_samples <- intersect(rownames(matrix_df), design_df$sample_id)
if (length(shared_samples) < 4) {
  stop("Need at least 4 shared samples to run differential expression")
}

matrix_df <- matrix_df[shared_samples, , drop = FALSE]
design_df <- design_df[match(shared_samples, design_df$sample_id), , drop = FALSE]

group <- factor(ifelse(design_df[[config$sample_type_column]] == config$tumor_label, "Tumor", "Normal"))
if (length(unique(group)) < 2) {
  sample_ids <- tolower(as.character(design_df$sample_id))
  inferred_normal <- grepl("\\.n$", sample_ids) | grepl("normal", sample_ids) | grepl("^n", sample_ids) | grepl("^(11|21|22)br", sample_ids)
  group <- factor(ifelse(inferred_normal, "Normal", "Tumor"))
}
if (length(unique(group)) < 2) {
  stop("Differential expression requires both tumor and normal samples")
}

expression_matrix <- t(as.matrix(matrix_df))
design_matrix <- model.matrix(~ 0 + group)
colnames(design_matrix) <- levels(group)

fit <- limma::lmFit(expression_matrix, design_matrix)
contrast_matrix <- limma::makeContrasts(Tumor - Normal, levels = design_matrix)
fit2 <- limma::contrasts.fit(fit, contrast_matrix)
fit2 <- limma::eBayes(fit2)

pep_count <- rowSums(!is.na(expression_matrix))
fit2$count <- pep_count
names(fit2$count) <- rownames(fit2$coefficients)
fit3 <- DEqMS::spectraCounteBayes(fit2, coef_col = 1)
result <- DEqMS::outputResult(fit3, coef_col = 1)
result$protein_id <- rownames(result)

write.table(result, file = config$output_path, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Wrote differential expression results to %s", config$output_path))
