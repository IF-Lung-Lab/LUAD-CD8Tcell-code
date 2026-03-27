# ============================================================
# 11_tcga_estimate_scores.R
# Reorganized from: sCell20.estimate.R
# Purpose:
#   - calculate ESTIMATE scores from bulk expression matrices
# Main figures supported: Fig. 6A
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(estimate)
})

outdir <- "results/11_estimate"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

cohort_ids <- c("GSE72094", "GSE31210", "GSE11969")
expr_base_dir <- "path/to/ea_GSE"

for (id in cohort_ids) {
  expFile <- file.path(expr_base_dir, id, "geoNormalize.txt")

  rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
  rt <- as.matrix(rt)
  rownames(rt) <- rt[, 1]
  exp <- rt[, 2:ncol(rt)]
  dimnames(exp) <- list(rownames(exp), colnames(exp))
  data <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames)
  data <- avereps(data)
  data <- data[rowMeans(data) > 0, ]

  out <- rbind(ID = colnames(data), data)
  write.table(out, file = paste0(id, "_uniq.symbol.txt"), sep = "\t", quote = FALSE, col.names = FALSE)

  filterCommonGenes(
    input.f = paste0(id, "_uniq.symbol.txt"),
    output.f = paste0(id, "_commonGenes.gct"),
    id = "GeneSymbol"
  )

  estimateScore(
    input.ds = paste0(id, "_commonGenes.gct"),
    output.ds = paste0(id, "_estimateScore.gct")
  )

  scores <- read.table(paste0(id, "_estimateScore.gct"), skip = 2, header = TRUE)
  rownames(scores) <- scores[, 1]
  scores <- t(scores[, 3:ncol(scores)])
  rownames(scores) <- gsub("\\.", "\\-", rownames(scores))
  out <- rbind(ID = colnames(scores), scores)
  write.table(out, file = paste0(id, "_scores.txt"), sep = "\t", quote = FALSE, col.names = FALSE)
}
