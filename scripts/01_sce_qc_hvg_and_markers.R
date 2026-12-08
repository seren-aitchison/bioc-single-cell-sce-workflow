suppressPackageStartupMessages(library(ggplot2))

dir.create("results", showWarnings = FALSE)
set.seed(42)

n_cells <- 300L
n_genes <- 180L
cell_type <- rep(c("Pop_A", "Pop_B", "Pop_C"), each = n_cells / 3)
mat <- matrix(rpois(n_genes * n_cells, lambda = 15), nrow = n_genes, ncol = n_cells)
rownames(mat) <- sprintf("G_%03d", seq_len(n_genes))
colnames(mat) <- sprintf("CELL_%03d", seq_len(n_cells))

mat[1:10, cell_type == "Pop_A"] <- mat[1:10, cell_type == "Pop_A"] + rpois(10 * 100, lambda = 30)
mat[11:20, cell_type == "Pop_B"] <- mat[11:20, cell_type == "Pop_B"] + rpois(10 * 100, lambda = 30)
mat[21:30, cell_type == "Pop_C"] <- mat[21:30, cell_type == "Pop_C"] + rpois(10 * 100, lambda = 30)

lib_size <- colSums(mat)
mito_pct <- runif(n_cells, min = 1, max = 22)
keep <- (lib_size >= quantile(lib_size, 0.10)) & (mito_pct <= 18)

qc_mat <- mat[, keep, drop = FALSE]
qc_type <- cell_type[keep]
norm_mat <- log1p(sweep(qc_mat, 2, colSums(qc_mat), "/") * 10000)

gene_mean <- rowMeans(norm_mat)
gene_var <- apply(norm_mat, 1, stats::var)
hvg_order <- order(gene_var, decreasing = TRUE)
top_hvgs <- head(hvg_order, 30L)

has_sce <- requireNamespace("SingleCellExperiment", quietly = TRUE)
if (has_sce) {
sce_obj <- SingleCellExperiment::SingleCellExperiment(
assays = list(counts = qc_mat, logcounts = norm_mat),
colData = S4Vectors::DataFrame(cell_id = colnames(qc_mat), cell_type = qc_type, mito_pct = mito_pct[keep])
)
saveRDS(sce_obj, "results/qc_single_cell_experiment.rds")
}

hvg_df <- data.frame(
gene = rownames(norm_mat)[top_hvgs],
mean_logcounts = round(gene_mean[top_hvgs], 4),
var_logcounts = round(gene_var[top_hvgs], 4),
stringsAsFactors = FALSE
)
write.csv(hvg_df, "results/sce_top30_hvgs.csv", row.names = FALSE)

plot_df <- data.frame(mean_expr = gene_mean, var_expr = gene_var, is_hvg = seq_along(gene_mean) %in% top_hvgs)
p <- ggplot(plot_df, aes(x = mean_expr, y = var_expr, color = is_hvg)) +
geom_point(alpha = 0.75, size = 1.9) +
labs(
title = "SingleCellExperiment HVG Mean-Variance Selection",
subtitle = sprintf("SingleCellExperiment active: %s | Retained cells: %d/%d", has_sce, sum(keep), n_cells),
x = "Mean Logcounts",
y = "Variance",
color = "Top 30 HVG"
) +
theme_minimal(base_size = 11)

ggsave("results/sce_hvg_mean_variance.png", plot = p, width = 7.8, height = 4.8, dpi = 300)
