#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_mtx_merge.R —— 合并 mtx 数据集各分片产出的髓系细胞 parts
#
# 输入：<OUTDIR>/parts/<ds>/<sample>.rds      （该样本的髓系细胞 counts，union 基因空间）
#       <OUTDIR>/parts/<ds>/_stats_*.csv      （逐样本统计）
#       <OUTDIR>/parts/<ds>/_union_genes.txt  （union 基因集）
# 输出：<OUTDIR>/<ds>_csc.h5                 （数据集级 CSC h5）
#       <OUTDIR>/<ds>_qc_summary.csv
#
# 合并方式：按 parts 文件名顺序读入，**手工拼接 CSC 三元组**
#           （indptr 偏移累加），行空间恒等于 union 基因集。
#           不用 do.call(cbind, ...) 以避免峰值内存翻倍。
#
# 用法: Rscript P1_stageA_mtx_merge.R [OUTDIR] [dataset1 dataset2 ...]
# =============================================================================
suppressMessages({library(data.table); library(Matrix); library(hdf5r)})

args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5"
DSS    <- if (length(args) >= 2) args[-1] else c("GSE231559", "GSE245552")

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""), "\n"); flush.console() }

write_csc_h5 <- function(data, indices, indptr, genes, barcodes, path) {
  h <- hdf5r::H5File$new(path, mode = "w")
  g <- h$create_group("matrix")
  g$create_dataset("data", as.numeric(data))
  g$create_dataset("indices", as.integer(indices))
  g$create_dataset("indptr", as.numeric(indptr))
  g$create_dataset("shape", as.integer(c(length(genes), length(barcodes))))
  g$create_dataset("barcodes", as.character(barcodes))
  ft <- g$create_group("features")
  ft$create_dataset("name", as.character(genes))
  h$flush(); h$close_all()
  chk <- hdf5r::H5File$new(path, mode = "r"); mg <- chk[["matrix"]]
  need <- c("data","indices","indptr","shape","barcodes")
  miss <- setdiff(need, names(mg))
  if (length(miss)) { chk$close_all(); stop("h5 缺项: ", paste(miss, collapse=",")) }
  if (!("name" %in% names(mg[["features"]]))) { chk$close_all(); stop("h5 缺 features/name") }
  chk$close_all(); invisible(NULL)
}

for (ds in DSS) {
  pdir <- file.path(OUTDIR, "parts", ds)
  out_h5 <- file.path(OUTDIR, paste0(ds, "_csc.h5"))
  if (!dir.exists(pdir)) { lg("[skip] ", ds, " 无 parts 目录"); next }
  all_genes <- readLines(file.path(pdir, "_union_genes.txt"))
  parts <- sort(list.files(pdir, pattern = "\\.rds$"))
  lg("== ", ds, " ==  part 数 ", length(parts))
  if (!length(parts)) next

  data_v <- list(); idx_v <- list(); bcs <- character(0)
  indptr_out <- 0; off <- 0
  for (i in seq_along(parts)) {
    piece <- readRDS(file.path(pdir, parts[i]))
    if (!identical(rownames(piece), all_genes))
      stop(parts[i], " 行空间与 union 基因集不一致")
    pp <- piece@p
    data_v[[i]] <- piece@x
    idx_v[[i]] <- piece@i
    indptr_out <- c(indptr_out, off + pp[2:length(pp)])
    off <- off + pp[length(pp)]
    bcs <- c(bcs, colnames(piece))
    rm(piece); invisible(gc())
  }
  data_all <- unlist(data_v, use.names = FALSE)
  idx_all <- unlist(idx_v, use.names = FALSE)
  rm(data_v, idx_v); invisible(gc())
  lg("  合并 ", length(all_genes), " 基因 x ", length(bcs), " 细胞, nnz ",
     format(length(data_all), big.mark = ","))
  write_csc_h5(data_all, idx_all, indptr_out, all_genes, bcs, out_h5)
  rm(data_all, idx_all, indptr_out); invisible(gc())
  lg("  写出 ", out_h5, " (", round(file.size(out_h5)/1e6, 1), " MB)")

  st <- do.call(rbind, lapply(sort(list.files(pdir, pattern = "^_stats_.*\\.csv$")),
                               function(f) data.table::fread(file.path(pdir, f),
                                                            data.table = FALSE)))
  st <- st[order(st$sample), ]
  write.csv(data.frame(dataset = ds, cells_pre_qc = sum(st$n_pre, na.rm = TRUE),
                        cells_post_qc = sum(st$n_qc, na.rm = TRUE),
                        cells_post_dbl = sum(st$n_dbl, na.rm = TRUE),
                        myeloid_cells = length(bcs),
                        myeloid_source = "marker",
                        n_samples = nrow(st)),
              file.path(OUTDIR, paste0(ds, "_qc_summary.csv")), row.names = FALSE)
  write.csv(st, file.path(OUTDIR, paste0(ds, "_batch_stats.csv")), row.names = FALSE)
  lg("  ", ds, " 汇总: pre=", sum(st$n_pre, na.rm=TRUE), " qc=", sum(st$n_qc, na.rm=TRUE),
     " dbl=", sum(st$n_dbl, na.rm=TRUE), " my=", length(bcs))
}
lg("=== 合并完成 ===")
