# ============================================================
# 08_validation_ntp_cmcaller.R
# Reorganized from: cmscaller.R
# Purpose:
#   - validate C1/C2 templates in external cohorts using CMScaller/NTP logic
# Main figures supported: Fig. 4A
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(CMScaller)
})

expFile <- "path/to/TCGA_Normalize-treatgroup.txt"
clusterFile <- "path/to/08.cluster_02.txt"
c1_module_dir <- "path/to/C1_modules"
c2_module_dir <- "path/to/C2_modules"
validation_ids <- c("GSE11969", "GSE31210", "GSE72094")
validation_expr_dir <- "path/to/ea_GSE"
outdir <- "results/08_ntp_cmcaller"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_module_genes <- function(dir_path, class_name) {
  geneFiles <- list.files(dir_path, pattern = "^module_", full.names = TRUE)
  geneVec <- c()
  for (geneFile in geneFiles) {
    gene <- read.table(geneFile, header = FALSE, sep = "\t", check.names = FALSE)
    geneVec <- c(geneVec, as.vector(gene[, 1]))
  }
  tmp <- data.frame(probe = geneVec, class = class_name, stringsAsFactors = FALSE)
  tmp$class <- as.factor(tmp$class)
  tmp
}

templates1 <- read_module_genes(c1_module_dir, "C1")
templates2 <- read_module_genes(c2_module_dir, "C2")
templates <- rbind(templates1, templates2)

# Optional TCGA differential prefilter branch from uploaded source
rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)
data <- data[rowMeans(data) > 0, ]

cluster <- read.table(clusterFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL)
group <- cluster[order(cluster$cluster), ]
conNum <- length(group[group$cluster == "C1", ]$cluster)
treatNum <- length(group[group$cluster == "C2", ]$cluster)
Type <- c(rep(1, conNum), rep(2, treatNum))
data <- data[, group$ID]

outTab <- data.frame()
for (i in row.names(data)) {
  rt <- data.frame(expression = data[i, ], Type = Type)
  wilcoxTest <- wilcox.test(expression ~ Type, data = rt)
  pvalue <- wilcoxTest$p.value
  conGeneMeans <- mean(data[i, 1:conNum])
  treatGeneMeans <- mean(data[i, (conNum + 1):ncol(data)])
  logFC <- treatGeneMeans - conGeneMeans
  conMed <- median(data[i, 1:conNum])
  treatMed <- median(data[i, (conNum + 1):ncol(data)])
  diffMed <- treatMed - conMed
  if (((logFC > 0) & (diffMed > 0)) | ((logFC < 0) & (diffMed < 0))) {
    outTab <- rbind(outTab, cbind(gene = i, conMean = conGeneMeans, treatMean = treatGeneMeans, logFC = logFC, pValue = pvalue))
  }
}
outTab$fdr <- p.adjust(as.numeric(as.vector(outTab$pValue)), method = "fdr")
outDiff <- outTab[as.numeric(as.vector(outTab$fdr)) < 0.05, ]

sameGene <- intersect(templates$probe, outDiff$gene)
rownames(templates) <- templates$probe
templates <- templates[sameGene, ]

for (i in validation_ids) {
  expFile_i <- file.path(validation_expr_dir, i, "geoNormalize.txt")
  rt <- read.table(expFile_i, header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL)

  if (is.numeric(rt[1, 1])) {
    exp_i <- rt[, 1:ncol(rt)]
    dimnames(exp_i) <- list(rownames(exp_i), colnames(exp_i))
    data_i <- matrix(as.numeric(as.matrix(exp_i)), nrow = nrow(exp_i), dimnames = dimnames(exp_i))
    data_i <- avereps(data_i)
    rt_i <- data_i[rowMeans(data_i) > 0, ]
  } else {
    rt <- rt[!duplicated(rt[, 1]), ]
    rownames(rt) <- rt[, 1]
    exp_i <- rt[, 2:ncol(rt)]
    dimnames(exp_i) <- list(rownames(exp_i), colnames(exp_i))
    data_i <- matrix(as.numeric(as.matrix(exp_i)), nrow = nrow(exp_i), dimnames = dimnames(exp_i))
    data_i <- avereps(data_i)
    rt_i <- data_i[rowMeans(data_i) > 0, ]
  }

  qx <- as.numeric(quantile(rt_i, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
  LogC <- ((qx[5] > 100) || ((qx[6] - qx[1]) > 50 && qx[2] > 0))
  if (LogC) {
    rt_i[rt_i < 0] <- 0
    data_i <- log2(rt_i + 1)
  }

  ref <- CMScaller(
    data_i,
    templates = templates,
    rowNames = "entrez",
    RNAseq = FALSE,
    nPerm = 1000,
    seed = NULL,
    FDR = 0.05,
    doPlot = TRUE,
    verbose = TRUE
  )

  out_ref <- ref[as.numeric(as.vector(ref$FDR)) < 0.05, , drop = FALSE]
  write.table(out_ref,
              file = file.path(outdir, paste0(i, "_CMScaller_assignment.txt")),
              sep = "\t", quote = FALSE, row.names = TRUE)
}
