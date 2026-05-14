args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Expected a YAML config path")
}

config_path <- args[[1]]
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required")
}
if (!requireNamespace("WGCNA", quietly = TRUE)) {
  stop("Package 'WGCNA' is required")
}

config <- yaml::read_yaml(config_path)
matrix_df <- read.delim(config$matrix_path, row.names = 1, check.names = FALSE)
trait_df <- read.delim(config$trait_table_path, row.names = 1, check.names = FALSE)

shared_samples <- intersect(rownames(matrix_df), rownames(trait_df))
if (length(shared_samples) < 10) {
  stop("Need at least 10 shared samples to run WGCNA")
}

matrix_df <- matrix_df[shared_samples, , drop = FALSE]
trait_df <- trait_df[shared_samples, , drop = FALSE]
matrix_df <- matrix_df[, colSums(is.na(matrix_df)) < nrow(matrix_df) * 0.5, drop = FALSE]
matrix_df <- matrix_df[, apply(matrix_df, 2, function(x) stats::sd(x, na.rm = TRUE) > 0), drop = FALSE]
matrix_df[is.na(matrix_df)] <- 0

WGCNA::enableWGCNAThreads()
soft_power <- as.integer(config$soft_power)
adjacency <- WGCNA::adjacency(matrix_df, power = soft_power)
tom <- WGCNA::TOMsimilarity(adjacency)
diss_tom <- 1 - tom
gene_tree <- stats::hclust(stats::as.dist(diss_tom), method = "average")
module_colors <- dynamicTreeCut::cutreeDynamic(dendro = gene_tree, distM = diss_tom, deepSplit = 2, pamRespectsDendro = FALSE)
module_colors <- WGCNA::labels2colors(module_colors)
eigengenes <- WGCNA::moduleEigengenes(matrix_df, colors = module_colors)$eigengenes

numeric_traits <- data.frame(lapply(trait_df, function(column) {
  if (is.numeric(column)) {
    return(column)
  }
  as.numeric(as.factor(column))
}), row.names = rownames(trait_df), check.names = FALSE)

module_trait_cor <- stats::cor(eigengenes, numeric_traits, use = "pairwise.complete.obs")
module_membership <- stats::cor(matrix_df, eigengenes, use = "pairwise.complete.obs")

output_dir <- config$output_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

module_table <- data.frame(protein_id = colnames(matrix_df), module_color = module_colors)
write.table(module_table, file = file.path(output_dir, "module_assignments.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(eigengenes, file = file.path(output_dir, "eigengenes.tsv"), sep = "\t", quote = FALSE, row.names = TRUE)
write.table(module_trait_cor, file = file.path(output_dir, "module_trait_correlations.tsv"), sep = "\t", quote = FALSE, row.names = TRUE)

hub_rows <- lapply(seq_len(ncol(module_membership)), function(index) {
  membership_values <- abs(module_membership[, index])
  data.frame(
    protein_id = names(sort(membership_values, decreasing = TRUE))[1:min(10, length(membership_values))],
    score = sort(membership_values, decreasing = TRUE)[1:min(10, length(membership_values))],
    eigengene = colnames(module_membership)[index]
  )
})
hub_df <- do.call(rbind, hub_rows)
write.table(hub_df, file = file.path(output_dir, "hub_proteins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("Wrote WGCNA outputs to %s", output_dir))
