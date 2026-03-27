# ============================================================
# 10_tcga_cnv_gistic.R
# Reorganized from: CNV.R
# Purpose:
#   - download TCGA-LUAD CNV segments
#   - visualize amplification and deletion burden with GISTIC outputs
# Main figures supported: Fig. 5B
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(TCGAbiolinks)
  library(tidyverse)
  library(circlize)
  library(glue)
  library(SummarizedExperiment)
  library(maftools)
  library(ggpubr)
})

outdir <- "results/10_cnv"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

cluFile <- "path/to/TCGA_cluster.txt"
all_lesions <- "path/to/all_lesions.conf_90.txt"
amp_genes <- "path/to/amp_genes.conf_90.txt"
del_genes <- "path/to/del_genes.conf_90.txt"
scores_gis <- "path/to/scores.gistic"

query <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Copy Number Variation",
  data.type = "Masked Copy Number Segment"
)
GDCdownload(query, method = "api")
GDCprepare(query = query, save = TRUE, save.filename = "LUAD_CNV_download.rda")

A <- load("./LUAD_CNV_download.rda")
tumorCNV <- eval(parse(text = A))
tumorCNV <- tumorCNV[, 2:7]
tumorCNV <- tumorCNV[, c("Sample", "Chromosome", "Start", "End", "Num_Probes", "Segment_Mean")]
write.table(tumorCNV, file = "LUAD_CNV_segments.txt", sep = "\t", quote = FALSE, row.names = FALSE)

luad.gistic <- readGistic(
  gisticAllLesionsFile = all_lesions,
  gisticAmpGenesFile = amp_genes,
  gisticDelGenesFile = del_genes,
  gisticScoresFile = scores_gis,
  isTCGA = TRUE
)

data_gn <- luad.gistic@cnv.summary
cluster <- read.table(cluFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL)
colnames(cluster) <- c("ID", "Cluster")

data_gn <- left_join(cluster, data_gn, by = c("ID" = "Tumor_Sample_Barcode")) %>%
  column_to_rownames("ID") %>%
  dplyr::select("Amp", "Del", "Cluster")

group <- levels(factor(data_gn$Cluster))
data_gn$Cluster <- factor(data_gn$Cluster, levels = group)
comp <- combn(group, 2)
my_comparisons <- vector("list", ncol(comp))
for (i in seq_len(ncol(comp))) my_comparisons[[i]] <- comp[, i]

bioCol <- c("#0066FF","#FF9900","#FF0000","#6E568C","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
bioCol <- bioCol[1:length(group)]

for (i in colnames(data_gn)[1:(ncol(data_gn) - 1)]) {
  violin <- ggplot(data_gn, aes(x = Cluster, y = !!as.name(i), color = Cluster)) +
    geom_jitter(alpha = 0.2, position = position_jitterdodge(jitter.width = 0.35, dodge.width = 0.8)) +
    geom_boxplot(alpha = 0.2, width = 0.45, position = position_dodge(width = 0.8), size = 0.75, outlier.colour = NA) +
    geom_violin(alpha = 0.2, width = 0.9, position = position_dodge(width = 0.8), size = 0.75) +
    scale_color_manual(values = bioCol) +
    theme_classic() +
    theme(text = element_text(size = 16)) +
    ylab(i) +
    theme(panel.border = element_rect(linetype = "solid", size = 1.2, fill = NA)) +
    stat_compare_means(comparisons = my_comparisons)

  pdf(file = paste0("CNV_", i, "_violin.pdf"), width = 6, height = 5)
  print(violin)
  dev.off()
}
