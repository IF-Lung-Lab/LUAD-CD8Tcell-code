# ============================================================
# 04_tcga_univariate_cox_prognostic_genes.R
# Reorganized from: sCell30.uniCox.R
# Purpose:
#   - test trajectory-derived genes for association with overall survival
#   - export significant prognostic genes for downstream clustering
# Main methods supported:
#   TCGA-LUAD univariate Cox regression on trajectory genes
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(survival)
})

# ----------------------------
# User parameters
# ----------------------------
expFile <- "path/to/tcga_trajectory_gene_expression.txt"
cliFile <- "path/to/time.txt"
outdir <- "results/04_tcga_unicox"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Read expression matrix
# ----------------------------
rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt)]
dimnames(exp) <- list(rownames(exp), colnames(exp))
data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
data <- avereps(data)
data <- data[rowMeans(data) > 0, ]

# Keep tumor samples only
group <- sapply(strsplit(colnames(data), "\\-"), "[", 4)
group <- sapply(strsplit(group, ""), "[", 1)
group <- gsub("2", "1", group)
data <- t(data[, group == 0, drop = FALSE])
rownames(data) <- gsub("(.*?)\\-(.*?)\\-(.*?)\\-(.*?)\\-.*", "\\1-\\2-\\3", rownames(data))
data <- avereps(data)

# ----------------------------
# Read clinical survival data
# ----------------------------
cli <- read.table(cliFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
cli$futime <- cli$futime / 365

sameSample <- intersect(rownames(data), rownames(cli))
data <- data[sameSample, , drop = FALSE]
cli <- cli[sameSample, , drop = FALSE]
rt <- cbind(cli, data)

# ----------------------------
# Univariate Cox regression
# ----------------------------
outTab <- data.frame()
sigGenes <- c("futime", "fustat")

for (i in colnames(rt[, 3:ncol(rt)])) {
  cox <- coxph(Surv(futime, fustat) ~ rt[, i], data = rt)
  coxSummary <- summary(cox)
  coxP <- coxSummary$coefficients[, "Pr(>|z|)"]
  if (coxP < 0.05) {
    sigGenes <- c(sigGenes, i)
    outTab <- rbind(
      outTab,
      cbind(
        id = i,
        HR = coxSummary$conf.int[, "exp(coef)"],
        HR.95L = coxSummary$conf.int[, "lower .95"],
        HR.95H = coxSummary$conf.int[, "upper .95"],
        pvalue = coxSummary$coefficients[, "Pr(>|z|)"]
      )
    )
  }
}

write.table(outTab, file = file.path(outdir, "uniCox.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

sigGeneExp <- rt[, sigGenes, drop = FALSE]
sigGeneExp <- rbind(id = colnames(sigGeneExp), sigGeneExp)
write.table(sigGeneExp, file = file.path(outdir, "tcga.uniSigExp.txt"),
            sep = "\t", quote = FALSE, col.names = FALSE)

# ----------------------------
# Forest plot
# ----------------------------
bioForest <- function(coxFile, forestFile, forestCol = c("red", "blue")) {
  rt <- read.table(coxFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
  gene <- rownames(rt)
  hr <- sprintf("%.3f", rt$HR)
  hrLow <- sprintf("%.3f", rt$HR.95L)
  hrHigh <- sprintf("%.3f", rt$HR.95H)
  Hazard.ratio <- paste0(hr, " (", hrLow, "-", hrHigh, ")")
  pVal <- ifelse(rt$pvalue < 0.001, "<0.001", sprintf("%.3f", rt$pvalue))

  pdf(file = forestFile, width = 6.5, height = 8)
  n <- nrow(rt)
  nRow <- n + 1
  ylim <- c(1, nRow)
  layout(matrix(c(1, 2), nc = 2), width = c(3, 2.5))

  xlim <- c(0, 3)
  par(mar = c(4, 2.5, 2, 1))
  plot(1, xlim = xlim, ylim = ylim, type = "n", axes = FALSE, xlab = "", ylab = "")
  text.cex <- 0.8
  text(0, n:1, gene, adj = 0, cex = text.cex)
  text(1.4, n:1, pVal, adj = 1, cex = text.cex)
  text(1.4, n + 1, "pvalue", cex = text.cex, font = 2, adj = 1)
  text(3, n:1, Hazard.ratio, adj = 1, cex = text.cex)
  text(3, n + 1, "Hazard ratio", cex = text.cex, font = 2, adj = 1)

  par(mar = c(4, 1, 2, 1), mgp = c(2, 0.5, 0))
  xlim <- c(0, max(as.numeric(hrHigh)) * 1.2)
  plot(1, xlim = xlim, ylim = ylim, type = "n", axes = FALSE, xlab = "Hazard ratio", ylab = "")
  arrows(as.numeric(hrLow), n:1, as.numeric(hrHigh), n:1, angle = 90, code = 3, length = 0.05, col = "darkblue", lwd = 2)
  boxcolor <- ifelse(as.numeric(hr) > 1, forestCol[1], forestCol[2])
  points(as.numeric(hr), n:1, pch = 15, cex = 1.2, col = boxcolor)
  abline(v = 1, col = "gray40", lty = 2, lwd = 2)
  axis(1)
  dev.off()
}

if (nrow(outTab) > 0) {
  bioForest(
    coxFile = file.path(outdir, "uniCox.txt"),
    forestFile = file.path(outdir, "forest.pdf"),
    forestCol = c("red", "blue")
  )
}
