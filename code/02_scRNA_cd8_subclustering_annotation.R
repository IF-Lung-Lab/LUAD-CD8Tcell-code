# ============================================================
# 02_scRNA_cd8_subclustering_annotation.R
# Reorganized from: 子集处理流程_单细胞.R
# Purpose:
#   - subset T cells and CD8+ T cells
#   - perform SCT integration and CD8 re-clustering
#   - annotate CD8+ T-cell states
# Main figures supported: Fig. 1B and Fig. 1C
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(Seurat)
  library(dplyr)
  library(magrittr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(tidyverse)
  library(clustree)
  library(data.table)
  library(ggsci)
  library(scRNAtoolVis)
})

# ----------------------------
# User parameters
# ----------------------------
input_rdata <- "path/to/T_cell_celltype_or_equivalent.RData"
outdir <- "results/02_cd8_subclustering"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# The uploaded source expects an object named `t_nea` or an equivalent T-cell subset.
# Replace this with your actual object loading step.
load(input_rdata)

if (!exists("t_nea")) {
  stop("The object `t_nea` was not found after loading input_rdata.")
}

# ----------------------------
# Helper function
# ----------------------------
annotate_clusters <- function(meta, anno_list, ref_col = "seurat_clusters", anno_col = "cell_type") {
  if (!anno_col %in% colnames(meta)) meta[, anno_col] <- "unknown"
  for (nm in names(anno_list)) {
    clust <- anno_list[[nm]]
    idx <- which(meta[, ref_col] %in% clust)
    if (length(idx) > 0) meta[idx, anno_col] <- nm
  }
  meta
}

# ----------------------------
# Re-integrate CD8 compartment by sample
# ----------------------------
seob_list <- list()
pbmc_list <- SplitObject(t_nea, split.by = "sample")

pbmc_list <- lapply(pbmc_list, function(x) {
  x <- CellCycleScoring(x, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
  x <- SCTransform(x, variable.features.n = 5000, vars.to.regress = "percent.mt", verbose = FALSE)
  x
})

features <- SelectIntegrationFeatures(object.list = pbmc_list, nfeatures = 5000)
pbmc_list <- PrepSCTIntegration(object.list = pbmc_list, anchor.features = features)
anchors <- FindIntegrationAnchors(object.list = pbmc_list, normalization.method = "SCT", anchor.features = features)
seob_list[["CD8"]] <- IntegrateData(anchorset = anchors, normalization.method = "SCT")
pbmc_MP <- seob_list[["CD8"]]

DefaultAssay(pbmc_MP) <- "integrated"
pbmc_MP <- RunPCA(pbmc_MP, npcs = 50, pc.genes = VariableFeatures(pbmc_MP))
pcSelect <- 30
pbmc_MP <- FindNeighbors(pbmc_MP, dims = 1:pcSelect)

old_cols <- grep("integrated_snn_res.", colnames(pbmc_MP@meta.data), value = TRUE)
if (length(old_cols) > 0) pbmc_MP@meta.data <- pbmc_MP@meta.data[, setdiff(colnames(pbmc_MP@meta.data), old_cols), drop = FALSE]

for (res in seq(3, 5, by = 0.1)) {
  pbmc_MP <- FindClusters(pbmc_MP, resolution = res)
}

pdf(file.path(outdir, "01_clustree_cd8.pdf"), width = 8, height = 6)
print(clustree(pbmc_MP, prefix = "integrated_snn_res.") + coord_flip())
dev.off()

pbmc_MP@meta.data$seurat_clusters <- pbmc_MP@meta.data$integrated_snn_res.3

DefaultAssay(pbmc_MP) <- "integrated"
pbmc_MP <- RunUMAP(pbmc_MP, dims = 1:pcSelect)
pbmc_MP <- RunTSNE(pbmc_MP, dims = 1:pcSelect)

# ----------------------------
# Marker discovery for CD8 subclusters
# ----------------------------
DefaultAssay(pbmc_MP) <- "RNA"
Idents(pbmc_MP) <- pbmc_MP@meta.data$integrated_snn_res.3
pbmc_markers <- FindAllMarkers(
  object = pbmc_MP,
  only.pos = FALSE,
  min.pct = 0.25,
  logfc.threshold = 0.5
)

sig_markers <- pbmc_markers %>%
  dplyr::filter(abs(avg_log2FC) > 0.5, p_val_adj < 0.05)

write.table(
  sig_markers,
  file = file.path(outdir, "02_clusterMarkers_CD8T.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# ----------------------------
# CD8 state annotation
# ----------------------------
pbmc_MP@meta.data <- annotate_clusters(
  meta = pbmc_MP@meta.data,
  anno_list = list(
    "Tem_RGCC+" = as.character(c(8, 0, 3)),
    "Tex"       = as.character(c(14, 1, 7, 19, 17)),
    "Terma"     = as.character(c(10)),
    "Teff"      = as.character(c(12)),
    "Tem_GZMK+" = as.character(c(2, 4, 6, 11, 18)),
    "Tcm"       = as.character(c(15)),
    "Trm"       = as.character(c(13, 5, 9, 16)),
    "Tn"        = as.character(c(20))
  ),
  ref_col = "seurat_clusters",
  anno_col = "cell_type"
)

cell_marker <- c(
  "CD8A","CD8B","GZMK","BTG1","BTG2","IL7R","CD44","CD69",
  "PDCD1","LAG3","TIGIT","TOX","CTLA4",
  "FGFBP2","CX3CR1","NKG7","GZMH","PLEK","FCGR3A",
  "NR4A1","HSPA1A","BAG3","JUN","DKK3"
)

pdf(file.path(outdir, "03_cd8_state_dotplot.pdf"), width = 12, height = 10)
jjDotPlot(
  object = pbmc_MP, assay = "RNA", id = "cell_type",
  gene = cell_marker, ytree = FALSE,
  cluster.order = c("Tex","Teff","Terma","Tem_RGCC+","Tem_GZMK+","Trm","Tcm","Tn"),
  bar.legendTitle = "avg.exp.scaled",
  x.text.angle = 45, x.text.vjust = 1,
  rescale = TRUE, dot.col = c("blue","white","red"),
  rescale.min = -1, midpoint = 0, rescale.max = 1
)
dev.off()

pdf(file.path(outdir, "04_cd8_state_umap.pdf"), width = 8, height = 6)
print(DimPlot(pbmc_MP, reduction = "umap", group.by = "cell_type", label = TRUE, pt.size = 0.2))
dev.off()

save(pbmc_MP, file = file.path(outdir, "CD8_state_annotated.RData"))
