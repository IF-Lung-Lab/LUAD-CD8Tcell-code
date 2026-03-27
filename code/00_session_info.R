# ============================================================
# 00_session_info.R
# Record R version and package versions for code sharing
# ============================================================

rm(list = ls())

output_dir <- "session_info"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

selected_packages <- c(
  "Seurat", "SeuratObject", "dplyr", "tidyr", "ggplot2", "patchwork",
  "SingleR", "celldex", "clustree", "SCP", "slingshot", "tradeSeq",
  "SingleCellExperiment", "survival", "ConsensusClusterPlus", "WGCNA",
  "clusterProfiler", "fgsea", "CMScaller", "maftools", "TCGAbiolinks",
  "estimate", "GSVA", "e1071", "preprocessCore", "oncoPredict",
  "ComplexHeatmap", "cmapR", "data.table", "limma"
)

safe_package_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(utils::packageVersion(pkg))
  } else {
    NA_character_
  }
}

package_manifest <- data.frame(
  package = selected_packages,
  version = vapply(selected_packages, safe_package_version, character(1)),
  stringsAsFactors = FALSE
)

utils::write.csv(
  package_manifest,
  file = file.path(output_dir, "installed_packages_selected.csv"),
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()), con = file.path(output_dir, "sessionInfo.txt"))
writeLines(capture.output(utils::sessionInfo()), con = file.path(output_dir, "base_sessionInfo.txt"))

message("Session information has been written to: ", normalizePath(output_dir))
