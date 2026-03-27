# ============================================================
# 03_scRNA_cd8_trajectory_slingshot_tradeSeq.R
# Reorganized from: 子集处理流程_单细胞.R
# Purpose:
#   - infer CD8+ T-cell trajectories with Slingshot
#   - identify dynamic genes with tradeSeq-style analysis
# Main figures supported: Fig. 2A-D
# Note:
#   - Legacy Monocle branches from the uploaded source are intentionally
#     excluded from this main script because the manuscript Methods cite
#     Slingshot and tradeSeq as the primary trajectory workflow.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(SCP)
  library(slingshot)
  library(SingleCellExperiment)
  library(tradeSeq)
  library(ComplexHeatmap)
  library(ggplot2)
})

# ----------------------------
# User parameters
# ----------------------------
input_rdata <- "results/02_cd8_subclustering/CD8_state_annotated.RData"
outdir <- "results/03_cd8_trajectory"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

load(input_rdata)
if (!exists("pbmc_MP")) stop("The object `pbmc_MP` was not found in input_rdata.")

DefaultAssay(pbmc_MP) <- "RNA"

# ----------------------------
# Slingshot trajectory inference
# ----------------------------
pancreas_sub <- RunSlingshot(
  srt = pbmc_MP,
  group.by = "cell_type",
  reduction = "UMAP",
  start = "Tn"
)

sample_col <- c(
  "#2CA02CFF","#1F77B4FF","#9467BDFF","#FF7F0EFF",
  "#8C564BFF","#D62728FF","#7F7F7FFF","#E377C2FF"
)

pdf(file.path(outdir, "01_slingshot_lineages_by_pseudotime.pdf"), width = 20, height = 8)
print(FeatureDimPlot(
  pancreas_sub,
  features = paste0("Lineage", 1:3),
  reduction = "UMAP",
  theme_use = "theme_blank"
))
dev.off()

pdf(file.path(outdir, "02_slingshot_lineages_by_celltype.pdf"), width = 10, height = 8)
print(CellDimPlot(
  pancreas_sub,
  group.by = "cell_type",
  reduction = "UMAP",
  lineages = paste0("Lineage", 1:3),
  lineages_span = 0.75,
  lineages_linewidth = 2,
  theme_use = "theme_blank",
  palcolor = sample_col
))
dev.off()

pdf(file.path(outdir, "03_slingshot_lineages_by_sample.pdf"), width = 20, height = 8)
print(CellDimPlot(
  pancreas_sub,
  group.by = "cell_type",
  split.by = "sample",
  reduction = "UMAP",
  palcolor = sample_col,
  lineages = paste0("Lineage", 1:3),
  lineages_span = 0.75,
  lineages_linewidth = 1.5,
  theme_use = "theme_blank"
))
dev.off()

# ----------------------------
# Dynamic features on lineages
# ----------------------------
pancreas_sub <- RunDynamicFeatures(
  srt = pancreas_sub,
  lineages = c("Lineage1", "Lineage3"),
  n_candidates = 250
)

dyn_lineage1 <- pancreas_sub@tools[["DynamicFeatures_Lineage1"]][["DynamicFeatures"]]
dyn_lineage2 <- pancreas_sub@tools[["DynamicFeatures_Lineage2"]][["DynamicFeatures"]]

write.table(dyn_lineage1, file = file.path(outdir, "04_dynamic_features_lineage1.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dyn_lineage2, file = file.path(outdir, "05_dynamic_features_lineage2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

ht <- DynamicHeatmap(
  srt = pancreas_sub,
  lineages = c("Lineage1", "Lineage2"),
  use_fitted = TRUE,
  reverse_ht = "Lineage1",
  species = "Homo sapiens",
  db = "GO_BP",
  anno_terms = TRUE,
  anno_keys = TRUE,
  anno_features = TRUE,
  heatmap_palette = "viridis",
  cell_annotation = "cell_type",
  separate_annotation = list("cell_type", c()),
  separate_annotation_palette = c("Paired", "Set1"),
  feature_annotation = c(),
  feature_annotation_palcolor = list(c("gold", "steelblue"), c("forestgreen")),
  pseudotime_label = 25,
  pseudotime_label_color = "red",
  height = 5,
  width = 2
)

pdf(file.path(outdir, "06_dynamic_heatmap.pdf"), width = 12, height = 7)
print(ht$plot)
dev.off()

pdf(file.path(outdir, "07_dynamic_plot_selected_genes.pdf"), width = 10, height = 6)
print(DynamicPlot(
  srt = pancreas_sub,
  lineages = c("Lineage1", "Lineage2"),
  group.by = "cell_type",
  features = c("CCL4", "RGS1", "CCL4L2"),
  compare_lineages = TRUE,
  compare_features = FALSE
))
dev.off()

# ----------------------------
# Slingshot + tradeSeq low-level branch
# ----------------------------
sce <- SingleCellExperiment(
  assays = list(counts = pbmc_MP@assays[["RNA"]]@counts)
)
reducedDims(sce)$UMAP <- Embeddings(pbmc_MP, "umap")

sce <- slingshot(
  sce,
  clusterLabels = pbmc_MP$cell_type,
  reducedDim = "UMAP",
  start.clus = "Tn"
)

counts_mat <- as.matrix(assay(sce, "counts"))
crv <- slingCurves(sce)
pt <- slingPseudotime(sce, na = FALSE)
cw <- slingCurveWeights(sce)

fit <- fitGAM(
  counts = counts_mat,
  pseudotime = pt,
  cellWeights = cw,
  nknots = 6,
  verbose = TRUE
)

assoc_res <- associationTest(fit)
assoc_res <- assoc_res[order(assoc_res$pvalue), , drop = FALSE]
assoc_res$gene <- rownames(assoc_res)

write.table(
  assoc_res,
  file = file.path(outdir, "08_tradeSeq_associationTest_all.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

topgenes <- assoc_res$gene[1:min(250, nrow(assoc_res))]
pst_ord <- order(pt[, 1], na.last = NA)
heatdata <- log1p(counts_mat[topgenes, pst_ord, drop = FALSE])

pdf(file.path(outdir, "09_tradeSeq_top250_heatmap.pdf"), width = 8, height = 10)
Heatmap(heatdata, name = "log1p(counts)", show_row_names = FALSE, show_column_names = FALSE)
dev.off()

save(sce, fit, assoc_res, pancreas_sub, file = file.path(outdir, "cd8_slingshot_tradeSeq_results.RData"))
