# ============================================================
# 01_scRNA_global_preprocessing_major_celltypes.R
# Reorganized from: 标准处理全流程_单细胞.R
# Purpose:
#   - create Seurat objects for healthy / early tumor / advanced tumor
#   - perform QC, SCTransform integration, PCA, clustering, UMAP
#   - identify major cell types and marker genes
# Main figures supported: Fig. 1A and the upstream part of Fig. 1B
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(Seurat)
  library(dplyr)
  library(magrittr)
  library(celldex)
  library(SingleR)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(tidyverse)
  library(clustree)
})

# ----------------------------
# User parameters
# ----------------------------
# The original source assumes the following objects are already present in memory:
# nLung, tlung, tLB, All_tLung
# Replace the load statement below with the file that creates these objects.

# load("path/to/raw_scRNA_input_objects.RData")
outdir <- "results/01_global_scRNA"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Input object checks
# ----------------------------
required_objects <- c("nLung", "tlung", "tLB", "All_tLung")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1), inherits = FALSE)]
if (length(missing_objects) > 0) {
  stop("Missing required input objects: ", paste(missing_objects, collapse = ", "))
}

# ----------------------------
# Build Seurat objects
# ----------------------------
pbmc_nLung <- CreateSeuratObject(
  counts = nLung, project = "nLung",
  min.cells = 10, min.features = 200,
  names.delim = "_", names.field = 2
)

pbmc_tLung <- CreateSeuratObject(
  counts = tlung, project = "tLung",
  min.cells = 10, min.features = 200,
  names.delim = "_", names.field = 2
)

pbmc_tLB <- CreateSeuratObject(
  counts = tLB, project = "tLB",
  min.cells = 10, min.features = 200,
  names.delim = "_", names.field = 2
)

pbmc_Allt <- CreateSeuratObject(
  counts = All_tLung, project = "All_tLung",
  min.cells = 10, min.features = 200,
  names.delim = "_", names.field = 2
)

pbmc_nLung[["sample"]] <- "normal"
pbmc_tLung[["sample"]] <- "E-tumor"
pbmc_tLB[["sample"]] <- "A-tumor"

pbmc_nLung[["group"]] <- "normal"
pbmc_tLung[["group"]] <- "tumor"
pbmc_tLB[["group"]] <- "tumor"

# ----------------------------
# Merge cohort objects
# ----------------------------
seob_nt <- list(normal = pbmc_nLung, tumor = pbmc_Allt)
seob_nea <- list(normal = pbmc_nLung, `E-tumor` = pbmc_tLung, `A-tumor` = pbmc_tLB)
seob_ea <- list(`E-tumor` = pbmc_tLung, `A-tumor` = pbmc_tLB)

pbmc_nt <- merge(x = seob_nt[[1]], y = seob_nt[-1], add.cell.ids = names(seob_nt))
pbmc_nea <- merge(x = seob_nea[[1]], y = seob_nea[-1], add.cell.ids = names(seob_nea))
pbmc_ea <- merge(x = seob_ea[[1]], y = seob_ea[-1], add.cell.ids = names(seob_ea))

# ----------------------------
# QC metrics
# ----------------------------
pbmc_nt[["percent.mt"]] <- PercentageFeatureSet(pbmc_nt, pattern = "^MT-")
pbmc_nea[["percent.mt"]] <- PercentageFeatureSet(pbmc_nea, pattern = "^MT-")
pbmc_ea[["percent.mt"]] <- PercentageFeatureSet(pbmc_ea, pattern = "^MT-")

pbmc_nt <- subset(pbmc_nt, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 10)
pbmc_nea <- subset(pbmc_nea, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 10)
pbmc_ea <- subset(pbmc_ea, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 10)

pdf(file.path(outdir, "01_feature_violin_nt.pdf"), width = 10, height = 6)
VlnPlot(pbmc_nt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "sample", log = TRUE, pt.size = 0.1)
dev.off()

pdf(file.path(outdir, "01_feature_violin_nea.pdf"), width = 10, height = 6)
VlnPlot(pbmc_nea, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "sample", log = TRUE, pt.size = 0.1)
dev.off()

pdf(file.path(outdir, "01_feature_violin_ea.pdf"), width = 10, height = 6)
VlnPlot(pbmc_ea, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "sample", log = TRUE, pt.size = 0.1)
dev.off()

# ----------------------------
# Sample-wise SCT integration
# ----------------------------
integrate_by_sample <- function(seu, nfeatures = 5000) {
  seu_list <- SplitObject(seu, split.by = "sample")
  seu_list <- lapply(seu_list, function(x) {
    x <- SCTransform(x, variable.features.n = nfeatures, vars.to.regress = "percent.mt", verbose = FALSE)
    x
  })
  features <- SelectIntegrationFeatures(object.list = seu_list, nfeatures = nfeatures)
  seu_list <- PrepSCTIntegration(object.list = seu_list, anchor.features = features)
  anchors <- FindIntegrationAnchors(object.list = seu_list, normalization.method = "SCT", anchor.features = features)
  IntegrateData(anchorset = anchors, normalization.method = "SCT")
}

pbmc_nt <- integrate_by_sample(pbmc_nt)
pbmc_nea <- integrate_by_sample(pbmc_nea)
pbmc_ea <- integrate_by_sample(pbmc_ea)

# ----------------------------
# Dimensional reduction and clustering
# ----------------------------
run_basic_pipeline <- function(seu, pc_use = 30, resolution = 0.5) {
  DefaultAssay(seu) <- "integrated"
  seu <- RunPCA(seu, npcs = 50, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:pc_use)
  seu <- FindClusters(seu, resolution = resolution)
  seu <- RunUMAP(seu, dims = 1:pc_use)
  seu <- RunTSNE(seu, dims = 1:pc_use)
  seu
}

pbmc_nt <- run_basic_pipeline(pbmc_nt, pc_use = 30, resolution = 0.5)
pbmc_nea <- run_basic_pipeline(pbmc_nea, pc_use = 30, resolution = 0.5)
pbmc_ea <- run_basic_pipeline(pbmc_ea, pc_use = 30, resolution = 0.5)

save(pbmc_nt, pbmc_nea, pbmc_ea, file = file.path(outdir, "global_scRNA_integrated_objects.RData"))

# ----------------------------
# Marker discovery
# ----------------------------
find_markers_export <- function(seu, prefix) {
  DefaultAssay(seu) <- "RNA"
  markers <- FindAllMarkers(
    object = seu,
    only.pos = FALSE,
    min.pct = 0.25,
    logfc.threshold = 1
  )
  sig_markers <- markers %>%
    dplyr::filter(abs(avg_log2FC) > 1, p_val_adj < 0.05)
  write.table(sig_markers,
              file = file.path(outdir, paste0(prefix, "_cluster_markers.txt")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(sig_markers)
}

find_markers_export(pbmc_nt, "nt")
find_markers_export(pbmc_nea, "nea")
find_markers_export(pbmc_ea, "ea")

# ----------------------------
# Example UMAP exports
# ----------------------------
pdf(file.path(outdir, "02_umap_nt.pdf"), width = 7, height = 6)
DimPlot(pbmc_nt, reduction = "umap", label = TRUE)
dev.off()

pdf(file.path(outdir, "02_umap_nea.pdf"), width = 7, height = 6)
DimPlot(pbmc_nea, reduction = "umap", group.by = "sample", label = TRUE)
dev.off()

pdf(file.path(outdir, "02_umap_ea.pdf"), width = 7, height = 6)
DimPlot(pbmc_ea, reduction = "umap", group.by = "sample", label = TRUE)
dev.off()
