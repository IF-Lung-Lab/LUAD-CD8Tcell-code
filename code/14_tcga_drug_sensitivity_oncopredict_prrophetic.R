# ============================================================
# 14_tcga_drug_sensitivity_oncopredict_prrophetic.R
# Reorganized from: pRRophetic.R
# Purpose:
#   - predict drug response from TCGA expression data
# Main figures supported: Fig. 7A
# Important note:
#   - The uploaded source file is named pRRophetic.R, but the actual code
#     uses oncoPredict::calcPhenotype. This discrepancy is documented here.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(oncoPredict)
  library(data.table)
  library(gtools)
  library(reshape2)
  library(ggpubr)
  library(ggplot2)
})

dir_train <- "path/to/GDSC_training_data"
expFile <- "path/to/TCGA_Normalize-treatgroup.txt"
clusterFile <- "path/to/08.cluster_tcga.txt"
outdir <- "results/14_drug_sensitivity"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

GDSC_expr <- readRDS(file = file.path(dir_train, "GDSC1_Expr (RMA Normalized and Log Transformed).rds"))
GDSC_res <- readRDS(file = file.path(dir_train, "GDSC1_Res.rds"))
GDSC_res <- exp(GDSC_res)

rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)
data <- data[rowMeans(data) > 0, ]

calcPhenotype(
  trainingExprData = GDSC_expr,
  trainingPtype = GDSC_res,
  testExprData = data,
  batchCorrect = "eb",
  powerTransformPhenotype = TRUE,
  removeLowVaryingGenes = 0.2,
  minNumSamples = 10,
  printOutput = TRUE,
  removeLowVaringGenesFrom = "rawData"
)

testPtype <- fread("./calcPhenotype_Output/DrugPredictions.csv", data.table = FALSE)
cluster <- read.table(clusterFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL)
rownames(cluster) <- cluster$ID

testPtype <- testPtype %>% t() %>% as.matrix(testPtype)
colnames(testPtype) <- testPtype[1, ]
testPtype <- testPtype[-1, ]
dimnames(testPtype) <- list(rownames(testPtype), colnames(testPtype))
exp <- testPtype
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
datExpr0 <- t(data[order(apply(data, 1, mad), decreasing = FALSE)[1:300], ])
datExpr0 <- cbind(cluster, datExpr0)
data <- datExpr0[, -1]
colnames(data) <- gsub("\\-", "_", colnames(data))

group <- levels(factor(data$cluster))
data$Cluster <- factor(data$cluster, levels = group)
comp <- combn(group, 2)
my_comparisons <- vector("list", ncol(comp))
for (i in seq_len(ncol(comp))) my_comparisons[[i]] <- comp[, i]

bioCol <- c("#0066FF","#FF9900","#FF0000","#6E568C","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
bioCol <- bioCol[1:length(group)]

dir.create("violin_plots", showWarnings = FALSE)

for (i in colnames(data)[2:min(51, ncol(data))]) {
  violin <- ggviolin(
    data, x = "cluster", y = i, fill = "Cluster",
    xlab = "Cluster", ylab = i, legend.title = "Cluster",
    palette = bioCol, add = "boxplot", add.params = list(fill = "white")
  ) +
    stat_compare_means(comparisons = my_comparisons, label = "p.signif")

  pdf(file = file.path("violin_plots", paste0("vioplot_", i, ".pdf")), width = 6, height = 5.5)
  print(violin)
  dev.off()
}
