# ============================================================
# 07_tcga_gsea.R
# Reorganized from: GSEA.R
# Purpose:
#   - perform differential analysis between clusters
#   - run GSEA on ranked genes
# Main figures supported: Fig. 3E-F
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(clusterProfiler)
  library(ReactomePA)
  library(AnnotationDbi)
  library(limma)
  library(msigdbr)
  library(GSEABase)
  library(BiocParallel)
  library(fgsea)
})

file <- "path/to/TCGA_Normalize-treatgroup.txt"
clifile <- "path/to/08.cluster_02.txt"
outdir <- "results/07_gsea"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

df <- read.table(file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
cluster <- read.table(clifile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
colnames(cluster) <- "Cluster"
nid <- paste0(rownames(cluster), "-T")
rownames(cluster) <- nid
cluster$ID <- nid
cluster <- arrange(cluster, cluster[, 1])

data <- as.matrix(df[, cluster$ID])
group <- cluster$Cluster
conNum <- length(group[group == "C1"])
treatNum <- length(group[group == "C2"])
Type <- c(rep(1, conNum), rep(2, treatNum))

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
write.table(outTab, file = "tcga.all.txt", sep = "\t", row.names = FALSE, quote = FALSE)

genelist <- outTab[outTab$fdr < 0.05, c("gene", "logFC")]
genelist <- genelist[order(genelist$logFC, decreasing = TRUE), ]
gene <- genelist$gene
ranked <- sort(as.numeric(genelist$logFC), decreasing = TRUE)
names(ranked) <- gene

gmt_hallmark <- read.gmt("path/to/h.all.v2022.1.Hs.symbols.gmt")
gmt_hallmark$term <- gsub("HALLMARK_", "", gmt_hallmark$term)
gmt_hallmark$term <- tolower(gsub("_", " ", gmt_hallmark$term))

kegg_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
  dplyr::select(gs_name, gene_symbol)
kegg_df$gs_name <- tolower(gsub("_", " ", gsub("KEGG_", "", kegg_df$gs_name)))
colnames(kegg_df) <- c("term", "gene")

go_df <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>%
  dplyr::select(gs_name, gene_symbol)
go_df$gs_name <- tolower(gsub("_", " ", gsub("GOBP_", "", go_df$gs_name)))
colnames(go_df) <- c("term", "gene")

fgsea_go <- fgsea(pathways = split(go_df$gene, go_df$term), stats = ranked, nperm = 10000)
fgsea_kegg <- fgsea(pathways = split(kegg_df$gene, kegg_df$term), stats = ranked, nperm = 10000)

write.table(fgsea_go, file = "fgsea_go.txt", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(fgsea_kegg, file = "fgsea_kegg.txt", sep = "\t", quote = FALSE, row.names = FALSE)
