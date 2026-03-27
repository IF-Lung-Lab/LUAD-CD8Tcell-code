# ============================================================
# 05_tcga_consensus_clustering.R
# Reorganized from: sCell16.cluster.R
# Purpose:
#   - perform consensus clustering on prognostic genes
#   - export TCGA cluster assignments
# Main figures supported: Fig. 3A and the cluster definition step
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(ConsensusClusterPlus)
  library(ggplot2)
})

# ----------------------------
# User parameters
# ----------------------------
expFile <- "path/to/geoNormalize_or_TCGA_expression.txt"
geneFile <- "path/to/prognostic_gene_list.txt"
workDir <- "results/05_consensus_clustering"
dir.create(workDir, recursive = TRUE, showWarnings = FALSE)
setwd(workDir)

# ----------------------------
# Read expression matrix
# ----------------------------
rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
rt <- avereps(data)

qx <- as.numeric(quantile(rt, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
LogC <- ((qx[5] > 100) || ((qx[6] - qx[1]) > 50 && qx[2] > 0))
if (LogC) {
  rt[rt < 0] <- 0
  rt <- log2(rt + 1)
}
data <- rt

gene <- read.table(geneFile, header = FALSE, sep = "\t", check.names = FALSE)
sameGene <- intersect(as.vector(gene[, 1]), rownames(data))
data <- data[sameGene, ]

# ----------------------------
# Consensus clustering
# ----------------------------
maxK <- 6
results <- ConsensusClusterPlus(
  data,
  maxK = maxK,
  reps = 100,
  pItem = 0.8,
  pFeature = 1,
  title = workDir,
  clusterAlg = "pam",
  distance = "euclidean",
  seed = 123456,
  plot = "png"
)

# Export 2-, 3-, and 4-cluster assignments
export_cluster <- function(clusterNum, prefix = "08.cluster") {
  cluster <- results[[clusterNum]][["consensusClass"]]
  cluster <- as.data.frame(cluster)
  cluster$cluster <- paste0("C", cluster$cluster)
  clusterOut <- rbind(ID = colnames(cluster), cluster)
  write.table(clusterOut,
              file = sprintf("%s_%02d.txt", prefix, clusterNum),
              sep = "\t", quote = FALSE, col.names = FALSE)
}

export_cluster(2)
export_cluster(3)
export_cluster(4)

# Alternative evaluation branch kept from the uploaded logic
results2 <- ConsensusClusterPlus(
  as.matrix(data),
  maxK = 9,
  reps = 100,
  pItem = 0.8,
  pFeature = 1,
  tmyPal = c("navy", "darkred"),
  title = file.path(workDir, "ConsensusCluster-tcga"),
  clusterAlg = "pam",
  distance = "euclidean",
  seed = 123456,
  plot = "pdf"
)

Kvec <- 2:9
x1 <- 0.1
x2 <- 0.9
PAC <- rep(NA, length(Kvec))
names(PAC) <- paste("K=", Kvec, sep = "")
for (i in Kvec) {
  M <- results2[[i]]$consensusMatrix
  Fn <- ecdf(M[lower.tri(M)])
  PAC[i - 1] <- Fn(x2) - Fn(x1)
}
optK <- Kvec[which.min(PAC)]

PAC <- as.data.frame(PAC)
PAC$K <- 2:9

pdf("PAC_plot.pdf", width = 6, height = 4)
print(ggplot(PAC, aes(factor(K), PAC)) + geom_col() + theme_bw())
dev.off()

write.table(data.frame(optK = optK), file = "optimal_k_by_PAC.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
