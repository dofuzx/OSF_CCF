#!/usr/bin/env Rscript
# P1_export_myeloid_gcount.R —— 导出髓系细胞在**完整基因空间**上的逐基因细胞数
# 用途：与「QC 通过细胞全集」口径的基因空间按**行索引**比较（基因名会被
# Seurat 把 '_' 换成 '-'，按名字比较会全不相交）。
# 输出: P1/_rebuild/_myeloid_gcount_full.csv  (gidx,gene,n_cells)
suppressMessages({library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
REB <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
PARTDIR <- file.path(REB, "parts_gse178341")

parts <- sort(list.files(PARTDIR, pattern = "\\.rds$"))
stopifnot(length(parts) > 0)
n_genes <- NULL; gcount <- NULL; n_cells <- 0L
for (p in parts) {
  m <- readRDS(file.path(PARTDIR, p))
  if (is.null(n_genes)) {
    n_genes <- nrow(m); gcount <- integer(n_genes)
  }
  stopifnot(nrow(m) == n_genes)
  gcount <- gcount + tabulate(m@i + 1L, nbins = n_genes)
  n_cells <- n_cells + ncol(m)
  rm(m); invisible(gc())
}
cat("parts =", length(parts), " 髓系细胞 =", n_cells, " 基因空间 =", n_genes, "\n")
out <- data.frame(gidx = seq_len(n_genes), n_cells = as.integer(gcount),
                  stringsAsFactors = FALSE)
write.csv(out, file.path(REB, "_myeloid_gcount_full.csv"), row.names = FALSE)
cat("已写出 _myeloid_gcount_full.csv；>=3 的基因数 =", sum(gcount >= 3), "\n")
