#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_mtx2h5.R —— GSE231559 / GSE245552（10x mtx 三联体）→ CSC HDF5
#
# 与归档 M2a_run.R 的对应关系
# -----------------------------------------------------------------------------
# 归档对这两个数据集走独立分支（不是 process_dataset）：
#   1) 逐样本 readMM → CreateSeuratObject(min.cells=3)
#   2) per-sample QC：nFeature_RNA > 200 & < 6000 & percent.mt < 20
#   3) scDblFinder → 取 singlet
#   4) 跨样本对齐基因行（union，缺失补 0）→ cbind
#   5) dataset-level CreateSeuratObject(min.cells=3)
#   6) myeloid_keep(s)：anno 只有 sample 列 → 无 Cell_type/clTopLevel/Global_Cluster
#      → **marker 兜底**：mac 均值 > max(epi, lym) 且 mac 均值 > 0.5
#
# v2 改动（2026-12-09）
# -----------------------------------------------------------------------------
# v1 的 cbind 直接失败：
#   Error in cbind.Matrix(x, y) : number of rows of matrices must match
# 根因：pieces 里存的是 per-sample min.cells=3 **过滤后**的行空间，
#       各样本保留基因数不同（19965 / 20400 / 12271 / 19057 ...），行数不齐。
#       归档的 cbind 是在 **union 基因空间** 上做的，不是过滤后的空间。
#
# v2 改为两段式（可断点续跑，崩溃不丢成果）：
#   段 1（逐样本）：QC → scDblFinder → marker 判定 → 落盘
#                   parts/<ds>/<sample>.rds（union 基因空间 + 该样本髓系细胞）
#                   parts/<ds>/_samples.csv（逐样本统计，增量追加）
#   段 2（合并）：按 parts 顺序读入，**手工拼接 CSC 三元组**（indptr 偏移累加），
#                   写出 <ds>_csc.h5；行空间恒等于 union 基因集。
# 断点续跑：已存在 part 文件的样本直接跳过，统计从 _samples.csv 汇总。
#
# 内存策略
# -----------------------------------------------------------------------------
# 归档的「先 cbind 全部样本再算 marker」在本机会 OOM：
#   GSE245552 QC 后 180,038 细胞 × 33,538 基因 ≈ 6.0e9 元素。
# 本脚本改为**逐样本 QC 后立即用 marker 规则判定**（marker 只需 24 个基因），
#   只保留髓系细胞的稀疏矩阵，再跨样本拼接。
#   marker 判定逐样本进行与归档全局判定等价，因为归档的 marker 均值
#   是逐细胞计算后再全局比较，与细胞来自哪个样本无关。
#
# 偏离声明（2026-12-09）
# -----------------------------------------------------------------------------
#   D1. scDblFinder **逐样本启用**，与归档 M2a_run.R 第 228-232 行一致。
#   D2. 跨样本基因 union 对齐时，缺失基因补 0（与归档一致）。
#   D3. per-sample min.cells=3 基因过滤**已启用**（归档第 221 行）。
#       实测：GSE231559 加此过滤后 cells_post_qc = 86,853，与归档
#       M2a_qc_summary.csv 完全一致；不加则为 86,862（差 9 个细胞）。
#       注意 per-GENE 细胞数必须用 tabulate(m@i+1)，diff(m@p) 是每列计数。
#   D4. marker 判定的分母用 union 基因集（等价于归档的数据集级
#       CreateSeuratObject(min.cells=3) 后 intersect(mac, rownames(s))：
#       12 个 mac marker 在 8.6 万细胞的数据集里必然都存在，分母恒为 12）。
#   D5. marker 逐样本判定 vs 归档的全局判定：marker 是逐细胞量
#       （colMeans 后逐细胞比较），与细胞来自哪个样本无关，故等价。
#   D6. scDblFinder 的 RNG 状态与归档不同（归档先跑完另外 5 个数据集才轮到
#       mtx 数据集，其间消耗了 RNG），故逐细胞 doublet 判定不与归档完全相同。
#
# 用法: Rscript P1_stageA_mtx2h5.R [DATADIR] [OUTDIR] [--dblfinder on|off]
# =============================================================================
suppressMessages({library(data.table); library(Matrix); library(hdf5r)})

## 归档 M2a_run.R 第 7 行 set.seed(20261122) —— 本脚本同样在开头固定全局种子。
set.seed(20261122)

args <- commandArgs(trailingOnly = TRUE)
DATA <- if (length(args) >= 1) args[1] else
  "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna"
OUTDIR <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5"
USE_DBL <- length(args) >= 3 && grepl("^on$", args[3])
SHARD   <- if (length(args) >= 4) as.integer(args[4]) else 0L
NSHARDS <- if (length(args) >= 5) as.integer(args[5]) else 1L
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

if (NSHARDS > 1L) {
  ## 本机 BiocParallel 版本中 register(BPPARAM, default=TRUE) 取 BPPARAM 对象，
  ## register(workers=1) 会报 "unused argument"。
  suppressMessages(BiocParallel::register(BiocParallel::SerialParam()))
  Sys.setenv(OMP_NUM_THREADS = "1")
}

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""), "\n"); flush.console() }

write_csc_h5 <- function(data, indices, indptr, genes, barcodes, path) {
  ## 注意：此处不能用 on.exit(h$close_all())。
  ## 后面还要以「只读」方式重开同一文件做写后校验，
  ## on.exit 的求值时机会让写句柄先被关闭，报 "id is invalid"。
  h <- hdf5r::H5File$new(path, mode = "w")
  g <- h$create_group("matrix")
  g$create_dataset("data", as.numeric(data))
  g$create_dataset("indices", as.integer(indices))
  g$create_dataset("indptr", as.numeric(indptr))
  g$create_dataset("shape", as.integer(c(length(genes), length(barcodes))))
  g$create_dataset("barcodes", as.character(barcodes))
  ft <- g$create_group("features")
  ft$create_dataset("name", as.character(genes))
  h$flush()
  h$close_all()
  chk <- hdf5r::H5File$new(path, mode = "r")
  mg <- chk[["matrix"]]
  need <- c("data", "indices", "indptr", "shape", "barcodes")
  miss <- setdiff(need, names(mg))
  if (length(miss)) { chk$close_all(); stop("h5 写入缺项: ", paste(miss, collapse = ",")) }
  if (!("features" %in% names(mg))) { chk$close_all(); stop("h5 写入缺 features group") }
  if (!("name" %in% names(mg[["features"]]))) { chk$close_all(); stop("h5 写入缺 features/name") }
  chk$close_all()
  invisible(NULL)
}

## marker 规则（与归档 myeloid_keep 的兜底分支逐字一致）
MAC_MK <- c("LYZ", "S100A8", "S100A9", "CD68", "CD14", "FCN1", "C1QA",
            "C1QB", "LST1", "TYROBP", "AIF1", "MSR1")
EPI_MK <- c("EPCAM", "KRT8", "KRT18", "KRT19", "MUC2", "CEACAM5")
LYM_MK <- c("CD3D", "CD3E", "MS4A1", "NKG7", "CD8A", "IL7R")

marker_sel <- function(m) {
  mac <- intersect(MAC_MK, rownames(m))
  epi <- intersect(EPI_MK, rownames(m))
  lym <- intersect(LYM_MK, rownames(m))
  ## 归档 colMeans 是在 **全基因 union 矩阵**上算的，
  ## 因此这里必须用 union 层面的分母（|mac| 等），缺失基因计 0。
  sc_mac <- Matrix::colMeans(m[mac, , drop = FALSE])
  sc_epi <- Matrix::colMeans(m[epi, , drop = FALSE])
  sc_lym <- Matrix::colMeans(m[lym, , drop = FALSE])
  sc_mac > pmax(sc_epi, sc_lym) & sc_mac > 0.5
}

## ---------------------------------------------------------------- 段 1：逐样本
process_ds_samples <- function(ds) {
  pdir <- file.path(OUTDIR, "parts", ds)
  dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
  ddir <- file.path(DATA, ds)
  gsm_samples <- sort(unique(sub("_(barcodes|features|matrix)\\..*$", "",
                                 list.files(ddir))))
  ## 分片：样本序号 %% NSHARDS == SHARD
  if (NSHARDS > 1L) {
    gsm_samples <- gsm_samples[(seq_along(gsm_samples) - 1L) %% NSHARDS == SHARD]
  }
  lg("== ", ds, " ==  样本数 ", length(gsm_samples), "  (分片 ", SHARD, "/", NSHARDS, ")")

  ## union 基因集（marker 分母需与 union 一致）
  ugf <- file.path(pdir, "_union_genes.txt")
  if (file.exists(ugf)) {
    all_genes <- readLines(ugf)
  } else {
    all_genes <- character(0)
    for (gs in list.files(ddir)) {
      if (!grepl("_features\\.tsv\\.gz$", gs)) next
      ft <- read.delim(gzfile(file.path(ddir, gs)),
                       header = FALSE, stringsAsFactors = FALSE)
      all_genes <- c(all_genes, make.unique(ft[[2]]))
    }
    all_genes <- unique(all_genes)
    ## 原子写（多分片并发时避免读到半截文件）
    tmpf <- paste0(ugf, ".tmp", SHARD)
    writeLines(all_genes, tmpf)
    file.rename(tmpf, ugf)
  }
  lg("  union 基因 ", length(all_genes))

  mac_g <- intersect(MAC_MK, all_genes); epi_g <- intersect(EPI_MK, all_genes)
  lym_g <- intersect(LYM_MK, all_genes)
  lg("  marker mac/epi/lym = ", length(mac_g), "/", length(epi_g), "/", length(lym_g))

  statfile <- file.path(pdir, sprintf("_stats_%02d.csv", SHARD))
  for (gs in gsm_samples) {
    samp <- sub("^GSM[0-9]+_", "", gs)
    partf <- file.path(pdir, paste0(samp, ".rds"))
    if (file.exists(partf)) {
      lg("    [skip-part] ", samp)
      next
    }
    bc <- read.delim(gzfile(file.path(ddir, paste0(gs, "_barcodes.tsv.gz"))),
                     header = FALSE, stringsAsFactors = FALSE)[[1]]
    ft <- read.delim(gzfile(file.path(ddir, paste0(gs, "_features.tsv.gz"))),
                     header = FALSE, stringsAsFactors = FALSE)
    m <- Matrix::readMM(gzfile(file.path(ddir, paste0(gs, "_matrix.mtx.gz"))))
    rownames(m) <- make.unique(ft[[2]])
    colnames(m) <- paste0(samp, "_", bc)
    n_pre <- ncol(m)
    n_g_raw <- nrow(m)

    ## union 对齐（缺失基因补 0）
    mm <- Matrix(0, nrow = length(all_genes), ncol = ncol(m),
                 dimnames = list(all_genes, colnames(m)), sparse = TRUE)
    common <- intersect(rownames(m), all_genes)
    mm[common, ] <- m[common, , drop = FALSE]
    rm(m); invisible(gc())

    ## per-sample min.cells=3（归档 M2a_run.R 第 221 行）
    ## per-GENE 细胞数必须用 tabulate(m@i+1)，不能用 diff(m@p)
    gcount <- tabulate(mm@i + 1L, nbins = nrow(mm))
    keep_g <- which(gcount >= 3)
    n_g_kept <- length(keep_g)
    mm_u <- mm                                  # union 基因集版本（marker 分母要用）
    mm <- mm[keep_g, , drop = FALSE]

    ## per-sample QC
    nfeat <- diff(mm@p)
    tot <- as.numeric(Matrix::colSums(mm))
    mt_i <- which(startsWith(toupper(rownames(mm)), "MT-"))
    mtv <- if (length(mt_i)) as.numeric(Matrix::colSums(mm[mt_i, , drop = FALSE]))
           else rep(0, ncol(mm))
    pct <- ifelse(tot > 0, mtv / pmax(tot, 1e-12) * 100, 0)
    qc <- (nfeat > 200) & (nfeat < 6000) & (pct < 20)
    n_qc <- sum(qc)
    mm <- mm[, qc, drop = FALSE]
    if (ncol(mm) < 10) {                        # 归档：ncol(s) < 10 的样本整样本跳过
      lg("    ", samp, ": pre=", n_pre, " qc=", n_qc, " dbl=0 my=0  [<10 跳过]")
      append_stat(statfile, data.frame(dataset = ds, sample = samp, n_pre = n_pre,
        n_qc = n_qc, n_dbl = 0, n_my = 0, n_g_raw = n_g_raw, n_g_kept = n_g_kept,
        skipped = "lt10"))
      next
    }

    ## doublet（归档口径：逐样本跑 scDblFinder，取 singlet）
    if (USE_DBL && requireNamespace("scDblFinder", quietly = TRUE)) {
      suppressMessages(library(Seurat))
      s <- Seurat::CreateSeuratObject(counts = mm, project = samp, min.cells = 3)
      sce <- as.SingleCellExperiment(s)
      sce <- scDblFinder::scDblFinder(sce)
      ok <- as.character(sce$scDblFinder.class) == "singlet"
      n_dbl <- sum(ok)
      mm <- SeuratObject::LayerData(s, layer = "counts")[, colnames(s)[ok]]
      rm(s, sce); invisible(gc())
    } else {
      n_dbl <- ncol(mm)
    }
    if (ncol(mm) < 10) {
      lg("    ", samp, ": pre=", n_pre, " qc=", n_qc, " dbl=", n_dbl, " my=0  [<10 跳过]")
      append_stat(statfile, data.frame(dataset = ds, sample = samp, n_pre = n_pre,
        n_qc = n_qc, n_dbl = n_dbl, n_my = 0, n_g_raw = n_g_raw, n_g_kept = n_g_kept,
        skipped = "lt10_post_dbl"))
      next
    }

    ## marker 兜底：归档在**数据集级**对象上算 marker（分母恒为 12/6/6），
    ## 这里用 union 基因集版本 mm_u 限定到 QC+doublet 后的细胞。
    sel <- marker_sel(mm_u[, colnames(mm), drop = FALSE])
    n_my <- sum(sel)
    if (!n_my) {
      append_stat(statfile, data.frame(dataset = ds, sample = samp, n_pre = n_pre,
        n_qc = n_qc, n_dbl = n_dbl, n_my = 0, n_g_raw = n_g_raw, n_g_kept = n_g_kept,
        skipped = "no_myeloid"))
      next
    }
    ## 落盘：union 基因空间 + 该样本髓系细胞
    piece <- mm_u[, colnames(mm)[sel], drop = FALSE]
    n_piece <- ncol(piece)
    saveRDS(piece, partf)
    rm(mm, mm_u, piece); invisible(gc())
    append_stat(statfile, data.frame(dataset = ds, sample = samp, n_pre = n_pre,
      n_qc = n_qc, n_dbl = n_dbl, n_my = n_my, n_g_raw = n_g_raw, n_g_kept = n_g_kept,
      skipped = ""))
    lg("    ", samp, ": pre=", n_pre, " qc=", n_qc, " dbl=", n_dbl, " my=", n_my,
       "  [细胞 ", n_piece, " 基因 ", n_g_raw, "->", n_g_kept, "]")
  }
}

append_stat <- function(statfile, row) {
  df <- if (file.exists(statfile))
    data.table::fread(statfile, data.table = FALSE) else row[0, , drop = FALSE]
  df <- rbind(df, row)
  utils::write.csv(df, statfile, row.names = FALSE)
}

## ---------------------------------------------------------------- 段 2：合并
merge_ds <- function(ds) {
  pdir <- file.path(OUTDIR, "parts", ds)
  out_h5 <- file.path(OUTDIR, paste0(ds, "_csc.h5"))
  all_genes <- readLines(file.path(pdir, "_union_genes.txt"))
  parts <- sort(list.files(pdir, pattern = "\\.rds$"))
  if (!length(parts)) stop(ds, " 无 part 可合并")

  ## 手工拼接 CSC 三元组（行空间恒定 = union 基因集）
  data_v <- list(); idx_v <- list(); bcs <- character(0)
  indptr_out <- 0
  off <- 0
  for (i in seq_along(parts)) {
    piece <- readRDS(file.path(pdir, parts[i]))
    stopifnot(identical(rownames(piece), all_genes))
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
  lg("  合并 ", ds, ": ", length(all_genes), " 基因 x ", length(bcs), " 细胞, nnz ",
     format(length(data_all), big.mark = ","))
  write_csc_h5(data_all, idx_all, indptr_out, all_genes, bcs, out_h5)
  lg("  写出 ", out_h5, " (", round(file.size(out_h5) / 1e6, 1), " MB)")

  st <- do.call(rbind, lapply(sort(list.files(pdir, pattern = "^_stats_.*\\.csv$")),
                               function(f) data.table::fread(file.path(pdir, f),
                                                            data.table = FALSE)))
  write.csv(data.frame(dataset = ds, cells_pre_qc = sum(st$n_pre),
                        cells_post_qc = sum(st$n_qc),
                        cells_post_dbl = sum(st$n_dbl),
                        myeloid_cells = sum(st$n_my),
                        myeloid_source = "marker",
                        n_samples = nrow(st)),
              file.path(OUTDIR, paste0(ds, "_qc_summary.csv")), row.names = FALSE)
  lg("  ", ds, " 汇总: pre=", sum(st$n_pre), " qc=", sum(st$n_qc),
     " dbl=", sum(st$n_dbl), " my=", sum(st$n_my))
}

lg("=== 10x mtx -> CSC h5 (v2 断点续跑, 分片版) ===")
lg("DATA = ", DATA); lg("OUTDIR = ", OUTDIR); lg("scDblFinder = ", USE_DBL)
lg("SHARD = ", SHARD, "/", NSHARDS)
for (ds in c("GSE231559", "GSE245552")) {
  if (file.exists(file.path(OUTDIR, paste0(ds, "_csc.h5")))) { lg("[skip-done] ", ds); next }
  process_ds_samples(ds)
  ## 分片模式下由 P1_stageA_mtx_merge.R 统一合并
  if (NSHARDS == 1L) merge_ds(ds)
}
if (NSHARDS == 1L) lg("=== 全部完成 ===")
else lg("=== 本分片完成，等待 P1_stageA_mtx_merge.R 合并 ===")
