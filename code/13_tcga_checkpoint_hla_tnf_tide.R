# ============================================================
# 13_tcga_checkpoint_hla_tnf_tide.R
# Reorganized from: sCell25.checkpoint.R and TIS.TIDE.R
# Purpose:
#   - compare checkpoint, HLA and TNF-family gene expression between clusters
#   - prepare TIDE input and visualize TIDE results
# Main figures supported: Fig. 6B-C
# Note:
#   - The TIS branch present in the uploaded source was excluded because it
#     is not a primary Methods step in the manuscript.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(reshape2)
  library(ggplot2)
  library(ggpubr)
  library(data.table)
  library(stringr)
  library(patchwork)
})

outdir <- "results/13_immune_features_tide"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

cohort_id <- "TCGA"
expFile <- "path/to/submap_or_tcga_matrix.txt"
clusterFile <- "path/to/cluster.txt"
geneFile <- "path/to/gene.txt"

# ----------------------------
# Expression of checkpoint, HLA and TNF genes
# ----------------------------
rt <- fread(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)

ICP_gene <- read.table(geneFile, header = FALSE, sep = "\t", check.names = FALSE)
sameGene <- intersect(rownames(data), as.vector(ICP_gene[, 1]))
data_ICP <- t(data[sameGene, ])

HLA_gene <- c(
  "HLA-A","HLA-B","HLA-C","HLA-E","HLA-F","HLA-G","HLA-DRB5","HLA-DRB1",
  "HLA-DRA","HLA-DQB2","HLA-DQB1","HLA-DQA2","HLA-DQA1","HLA-DPB1","HLA-DPA1",
  "HLA-DOB","HLA-DOA","HLA-DMB","HLA-DMA"
)
sameGene <- intersect(rownames(data), HLA_gene)
data_HLA <- t(data[sameGene, ])

TNF_gene <- c("TNFRSF9","TNFRSF8","TNFRSF4","TNFRSF25","TNFRSF18","TNFRSF14","ICOS","CD40LG","CD28","CD27","CD226","CD2")
sameGene <- intersect(rownames(data), TNF_gene)
data_TNF <- t(data[sameGene, ])

cluster <- read.table(clusterFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

plot_gene_box <- function(mat, outfile, ylab_txt) {
  rt1 <- cbind(mat, cluster)
  data_plot <- reshape2::melt(rt1, id.vars = c("cluster"))
  colnames(data_plot) <- c("cluster", "Gene", "Expression")

  group <- levels(factor(data_plot$cluster))
  gene <- levels(factor(data_plot$Gene))
  data_plot$cluster <- factor(data_plot$cluster, levels = group)
  data_plot$Gene <- factor(data_plot$Gene, levels = sort(gene))

  bioCol <- c("#0066FF","#FF9900","#FF0000","#6E568C","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
  bioCol <- bioCol[1:length(group)]

  boxplot <- ggboxplot(
    data_plot, x = "Gene", y = "Expression", fill = "cluster",
    orientation = "horizontal", xlab = "", ylab = ylab_txt,
    legend.title = "Cluster", width = 1, palette = bioCol
  ) +
    rotate_x_text(50) +
    theme(panel.border = element_rect(linetype = "solid", size = 1.2, fill = NA)) +
    stat_compare_means(method = "wilcox.test", aes(group = cluster), label = "p.signif")

  pdf(outfile, width = 6, height = 8)
  print(boxplot)
  dev.off()
}

plot_gene_box(data_ICP, "01_ICP_boxplot.pdf", "Gene expression")
plot_gene_box(data_HLA, "02_HLA_boxplot.pdf", "Gene expression")
plot_gene_box(data_TNF, "03_TNF_boxplot.pdf", "Gene expression")

# ----------------------------
# TIDE input preparation
# ----------------------------
tcga_expr_for_tide <- "path/to/TCGA_Normalize.txt"
tide_cluster_file <- "path/to/08.cluster_tcga.txt"

rt <- read.table(tcga_expr_for_tide, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)
Expr <- t(apply(data, 1, function(x) x - mean(x)))
write.table(Expr, "04_TIDE_input_centered_expression.txt", sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)

# ----------------------------
# TIDE result visualization
# ----------------------------
# This block assumes TIDE_result.csv was downloaded from the TIDE web server.
result <- data.table::fread("TIDE_result.csv")
exp_result <- data.frame(
  TIDE = result$TIDE,
  MSI = result$`MSI Expr Sig`,
  Dysfunction = result$Dysfunction,
  Exclusion = result$Exclusion,
  row.names = result$Patient
)

cluster <- read.table(tide_cluster_file, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
colnames(cluster) <- "Cluster"
nid <- paste0(rownames(cluster), "-T")
rownames(cluster) <- nid

sameSample <- intersect(rownames(cluster), rownames(exp_result))
data <- cbind(exp_result[sameSample, , drop = FALSE], cluster[sameSample, , drop = FALSE])

group <- levels(factor(data$Cluster))
data$Cluster <- factor(data$Cluster, levels = group)
comp <- combn(group, 2)
my_comparisons <- vector("list", ncol(comp))
for (i in seq_len(ncol(comp))) my_comparisons[[i]] <- comp[, i]

bioCol <- c("#0066FF","#FF9900","#FF0000","#6E568C","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
bioCol <- bioCol[1:length(group)]

for (metric in c("TIDE", "MSI", "Dysfunction", "Exclusion")) {
  violin <- ggviolin(
    data, x = "Cluster", y = metric, fill = "Cluster",
    xlab = "Cluster", ylab = metric, legend.title = "Cluster",
    palette = bioCol, add = "boxplot", add.params = list(fill = "white")
  ) +
    stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif")

  pdf(file = paste0("05_", metric, "_violin.pdf"), width = 6, height = 5.5)
  print(violin)
  dev.off()
}
