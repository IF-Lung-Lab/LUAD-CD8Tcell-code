# ============================================================
# 06_tcga_wgcna.R
# Reorganized from: sCell28.WGCNA.R
# Purpose:
#   - build a co-expression network on TCGA-LUAD
#   - identify phenotype-associated modules
# Main figures supported: Fig. 3C-D
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(WGCNA)
  library(dplyr)
})

options(stringsAsFactors = FALSE)
enableWGCNAThreads()

expFile <- "path/to/tcga.share.txt"
cliFile <- "path/to/clinical.txt"
outdir <- "results/06_wgcna"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)
data <- data[apply(data, 1, sd) > 0, ]

group <- sapply(strsplit(colnames(data), "\\-"), "[", 4)
group <- sapply(strsplit(group, ""), "[", 1)
group <- gsub("2", "1", group)
data <- data[, group == 0, drop = FALSE]
data <- t(data)
rownames(data) <- gsub("(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1-\\2-\\3", rownames(data))
datExpr0 <- avereps(data)

gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]

sampleTree <- hclust(dist(datExpr0), method = "average")
pdf("01_sample_clustering.pdf", width = 16, height = 9)
plot(sampleTree, main = "Sample clustering to detect outliers", sub = "", xlab = "")
abline(h = 10000, col = "red")
dev.off()

clust <- cutreeStatic(sampleTree, cutHeight = 10000, minSize = 10)
keepSamples <- (clust == 1)
datExpr0 <- datExpr0[keepSamples, ]

powers <- 1:20
sft <- pickSoftThreshold(datExpr0, powerVector = powers, verbose = 5)

pdf("02_scale_independence.pdf", width = 9, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold", ylab = "Scale Free Topology Model Fit", type = "n")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2], labels = powers, col = "red")
abline(h = 0.90, col = "red")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold", ylab = "Mean Connectivity", type = "n")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")
dev.off()

softPower <- sft$powerEstimate
adjacency <- adjacency(datExpr0, power = softPower)
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM
geneTree <- hclust(as.dist(dissTOM), method = "average")

pdf("03_gene_clustering.pdf", width = 12, height = 9)
plot(geneTree, xlab = "", sub = "", main = "Gene clustering on TOM-based dissimilarity", labels = FALSE, hang = 0.04)
dev.off()

dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM, deepSplit = 2,
                             pamRespectsDendro = FALSE, minClusterSize = 30)
dynamicColors <- labels2colors(dynamicMods)

MEList <- moduleEigengenes(datExpr0, colors = dynamicColors)
MEs <- MEList$eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

pdf("04_module_clustering.pdf", width = 7, height = 6)
plot(METree, main = "Clustering of module eigengenes")
dev.off()

write.table(data.frame(gene = colnames(datExpr0), module = dynamicColors),
            file = "module_assignment.txt", sep = "\t", quote = FALSE, row.names = FALSE)

save(datExpr0, dynamicColors, MEs, TOM, geneTree, file = "wgcna_workspace.RData")
