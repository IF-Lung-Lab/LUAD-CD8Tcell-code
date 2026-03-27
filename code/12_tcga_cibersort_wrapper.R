# ============================================================
# 12_tcga_cibersort_wrapper.R
# Wrapper added for GitHub organization
# Uses the original CIBERSORT implementation in third_party/CIBERSORT.R
# Purpose:
#   - run CIBERSORT with 1000 permutations on bulk expression data
# Main figures supported: Fig. 6B
# Note:
#   - This wrapper was added because the uploaded source contained the
#     CIBERSORT function implementation but not a dataset-specific runner.
#   - Update all file paths before running.
# ============================================================

rm(list = ls())

source("third_party/CIBERSORT.R")

# ----------------------------
# User parameters
# ----------------------------
signature_matrix <- "path/to/LM22_or_other_signature_matrix.txt"
mixture_file <- "path/to/bulk_expression_matrix.txt"
perm <- 1000
QN <- TRUE
outdir <- "results/12_cibersort"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

res <- CIBERSORT(
  sig_matrix = signature_matrix,
  mixture_file = mixture_file,
  perm = perm,
  QN = QN
)

write.table(res, file = "CIBERSORT_results_processed.txt",
            sep = "\t", quote = FALSE, row.names = TRUE)
