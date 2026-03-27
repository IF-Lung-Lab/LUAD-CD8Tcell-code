# ============================================================
# 09_tcga_snv_maftools.R
# Reorganized from: SNV.R
# Purpose:
#   - process TCGA-LUAD somatic mutations
#   - generate maftools summary, oncoplot, Ti/Tv and interaction plots
# Main figures supported: Fig. 5A and Fig. 5C
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(maftools)
  library(dplyr)
  library(data.table)
  library(RColorBrewer)
})

outdir <- "results/09_snv"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

clusterFile <- "path/to/08.cluster_02.txt"
cliFile <- "path/to/clinical.txt"

query <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  access = "open",
  legacy = FALSE,
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)
GDCdownload(query)
maf <- GDCprepare(query)

cluster <- read.table(clusterFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
colnames(cluster) <- c("Cluster")
clinical <- read.table(cliFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

sameSample <- intersect(rownames(cluster), rownames(clinical))
laml.clin <- cbind(clinical[sameSample, , drop = FALSE], cluster[sameSample, , drop = FALSE])
laml.clin$Tumor_Sample_Barcode <- rownames(laml.clin)
cp <- laml.clin$Tumor_Sample_Barcode

maf <- maf[substring(maf$Tumor_Sample_Barcode, 1, 12) %in% cp, ]
maf$Tumor_Sample_Barcode <- substring(maf$Tumor_Sample_Barcode, 1, 12)

maf.data <- maftools::read.maf(maf = maf, clinicalData = laml.clin)

pdf("01_plotmafSummary.pdf", width = 12, height = 5)
plotmafSummary(maf = maf.data, rmOutlier = TRUE, addStat = "median", dashboard = TRUE, titvRaw = FALSE)
dev.off()

fabcolors1 <- c("#0072B2", "#E69F00")
names(fabcolors1) <- c("C1", "C2")
fabcolors2 <- c("#8DD3C7", "#FFFFB3", "#BEBADA")
fabcolors3 <- c("#B3DE69", "#FCCDE5")
names(fabcolors2) <- c("Ex", "Cur", "Never")
names(fabcolors3) <- c("I ~ IIIA", "IIIB ~ IV")
fabcolors <- list(Cluster = fabcolors1, Smoking = fabcolors2, Stage_1 = fabcolors3)

pdf("02_oncoplot_top20.pdf", width = 10, height = 5)
oncoplot(maf = maf.data, top = 20, clinicalFeatures = c("Cluster"), annotationColor = fabcolors)
dev.off()

pdf("03_titv.pdf", width = 8, height = 4)
luad.titv <- titv(maf = maf.data, plot = FALSE, useSyn = TRUE)
plotTiTv(res = luad.titv)
dev.off()

pdf("04_somaticInteractions_all.pdf", width = 5, height = 5)
somaticInteractions(maf = maf.data, top = 20, pvalue = c(0.05, 0.1))
dev.off()

maf.High <- subsetMaf(maf = maf.data, tsb = rownames(subset(maf.data@clinical.data, Cluster == "C1")))
maf.Low  <- subsetMaf(maf = maf.data, tsb = rownames(subset(maf.data@clinical.data, Cluster == "C2")))

pdf("05_somaticInteractions_C1.pdf", width = 5, height = 5)
somaticInteractions(maf = maf.High, top = 20, pvalue = c(0.05, 0.1))
dev.off()

pdf("06_somaticInteractions_C2.pdf", width = 5, height = 5)
somaticInteractions(maf = maf.Low, top = 20, pvalue = c(0.05, 0.1))
dev.off()

save(maf.data, maf.High, maf.Low, file = "snv_maftools_workspace.RData")
