# ============================================================
# 15_tcga_cmap_visualization.R
# Reorganized from: cmap可视化.R
# Purpose:
#   - visualize Connectivity Map normalized connectivity scores
# Main figures supported: Fig. 7B-C
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(RColorBrewer)
  library(circlize)
  library(ComplexHeatmap)
  library(ggsci)
  library(cmapR)
  library(reshape2)
  library(ggpubr)
})

outdir <- "results/15_cmap"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)

allC1 <- read.table("path/to/C1_allgene.txt", header = FALSE, sep = "\t", check.names = FALSE)
rownames(allC1) <- allC1$V1
allC2 <- read.table("path/to/C2_allgene.txt", header = FALSE, sep = "\t", check.names = FALSE)
rownames(allC2) <- allC2$V1
rt <- read.table("path/to/tcga.diffC1vsC2.txt", header = TRUE, sep = "\t", check.names = FALSE)

upgene <- rt[rt$logFC > 0 & rt$fdr < 0.05, ]$gene
downgene <- rt[rt$logFC < 0 & rt$fdr < 0.05, ]$gene

same_C1_up <- intersect(upgene, allC1$V1)
same_C2_up <- intersect(upgene, allC2$V1)
same_C1_down <- intersect(downgene, allC1$V1)
same_C2_down <- intersect(downgene, allC2$V1)

write.table(same_C1_up, file = "./C1_up.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
write.table(same_C2_up, file = "./C2_up.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
write.table(same_C1_down, file = "./C1_down.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
write.table(same_C2_down, file = "./C2_down.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

g <- parse_gctx("path/to/C1/matrices/query/ncs.gctx")
g.fdr <- parse_gctx("path/to/C1/matrices/query/fdr_qvalue.gctx")
x <- cbind(g@rdesc, data.frame(fdr = g.fdr@mat, value = g@mat))
colnames(x)[(ncol(x) - 1):(ncol(x))] <- c("fdr", "ncs")

gB <- parse_gctx("path/to/C2/matrices/query/ncs.gctx")
gB.fdr <- parse_gctx("path/to/C2/matrices/query/fdr_qvalue.gctx")
xB <- cbind(gB@rdesc, data.frame(fdr = gB.fdr@mat, value = gB@mat))
colnames(xB)[(ncol(xB) - 1):(ncol(xB))] <- c("fdr", "ncs")

x <- x[x$fdr < 0.05 & x$moa != "-666", ]
xB <- xB[xB$fdr < 0.05 & xB$moa != "-666", ]

tmp <- data.frame(line = tapply(x$ncs, x$pert_iname, function(y) which.max(abs(y))))
x <- do.call(rbind, lapply(rownames(tmp), function(y) x[x$pert_iname == y, ][tmp[y, "line"], ]))

tmp <- data.frame(line = tapply(xB$ncs, xB$pert_iname, function(y) which.max(abs(y))))
xB <- do.call(rbind, lapply(rownames(tmp), function(y) xB[xB$pert_iname == y, ][tmp[y, "line"], ]))

dm <- rbind(
  cbind(x[x$pert_iname %in% c(x[order(x$ncs), "pert_iname"][1:100], x[order(x$ncs, decreasing = TRUE), "pert_iname"][1:100]), ], group = "C1"),
  cbind(xB[xB$pert_iname %in% c(xB[order(xB$ncs), "pert_iname"][1:100], xB[order(xB$ncs, decreasing = TRUE), "pert_iname"][1:100]), ], group = "C2")
)

dm2 <- dcast(dm, formula = pert_iname + group + pert_itime + pert_idose ~ cell_iname,
             value.var = "ncs", fun.aggregate = sum)
dm2 <- cbind(dm2[, 1:4], ncs = apply(dm2[5:ncol(dm2)], 1, function(y) mean(y[y != 0])))
dm2 <- dm2[abs(dm2$ncs) > 0, ]
dm2 <- dcast(dm2, pert_iname + pert_itime + pert_idose ~ group)
dm2[is.na(dm2)] <- 0

dm2$Group <- "discordant"
dm2$Group[intersect(which(dm2$C1 > 0), which(dm2$C2 > 0))] <- "positive"
dm2$Group[intersect(which(dm2$C1 < 0), which(dm2$C2 < 0))] <- "negative"

pdf("01_cmap_scatter.pdf", width = 7, height = 6)
print(
  ggscatter(
    dm2, x = "C1", y = "C2", color = "Group",
    palette = c("#BBBBBB", "#135078", "#F94240"),
    size = 2, repel = TRUE,
    xlab = "Connectivity score of C1",
    ylab = "Connectivity score of C2"
  ) + theme(text = element_text(size = 15), legend.text = element_text(size = 13))
)
dev.off()
