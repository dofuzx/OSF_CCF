#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_gse178341_dbl.R —— GSE178341 补齐 doublet 过滤（归档口径，v2 分片版）
#
# 归档 M2a_run.R 的 qc_by_sample() 对**每个样本**执行：
#   CreateSeuratObject(sub, min.cells=3) -> percent.mt
#   -> subset(nFeature>200 & <6000 & percent.mt<20) -> scDblFinder -> singlet
# GSE178341 共 180 个 batch（batchID），归档逐 batch 独立跑上述流程。
#
# v2 相对 v1 的保真度修正
# -----------------------------------------------------------------------------
# F1. scDblFinder 调用方式
#     v1: 把 20 个 batch 合并后 scDblFinder(sce, samples="batchID")
#         → scDblFinder 的 KNN 建在合并集上，跨 batch 邻居会互相影响，
#           **不等价**于归档的逐 batch 独立调用。
#     v2: 逐 batch 独立调用 scDblFinder(sce)（无 samples 参数），
#         与归档 qc_by_sample 的循环逐字一致。
# F2. per-batch min.cells=3 基因过滤
#     v1: CreateSeuratObject(min.cells=0) 于全基因空间 → 漏掉了归档的
#         per-batch 基因过滤，nFeature/percent.mt/scDblFinder 输入基因空间都不同。
#     v2: 用 Python 端写入的 genes_mincells（该 batch 内表达细胞数 >=3 的基因）
#         先行子集，复现 CreateSeuratObject(counts=sub, min.cells=3)。
#         归档保留的 counts 是**全基因空间**（qc_by_sample 末尾
#         `counts <- counts[, keep_cols]`，基因空间不变），
#         故 doublet 判定在过滤后空间做，最终保留的 counts 仍用全基因空间。
# F3. 输入自包含
#     v1: 依赖 Python 端最后才写出的 manifest.csv / cell_annotation.csv。
#     v2: 直接扫 BATCHDIR 的 *.h5；注释与 per-batch 细胞数从归档原始
#         GSE178341_cluster.csv.gz 直接读取（sampleID 即 barcode，已实测完全一致）。
#
# 分片并行
# -----------------------------------------------------------------------------
#   Rscript P1_stageA_gse178341_dbl.R <BATCHDIR> <OUTDIR> <SHARD> <NSHARDS>
# 每个分片把「本 batch 的髓系细胞 counts（全基因空间）」落盘为
#   parts_gse178341/<batchID>.rds
# 并把统计追加到   parts_gse178341/_stats_<SHARD>.csv
# 合并由 P1_stageA_gse178341_merge.R 完成。
#
# 归档基线: pre=370115  post_qc=252726  post_dbl=242423  myeloid=35374 (provided)
# =============================================================================
suppressMessages({
  library(Seurat); library(scDblFinder); library(Matrix); library(hdf5r)
})
SEED <- 20261122
set.seed(SEED)

args <- commandArgs(trailingOnly = TRUE)
BATCHDIR <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/GSE178341_batches"
OUTDIR  <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
SHARD   <- if (length(args) >= 3) as.integer(args[3]) else 0L
NSHARDS <- if (length(args) >= 4) as.integer(args[4]) else 1L

PARTDIR <- file.path(OUTDIR, "parts_gse178341")
dir.create(PARTDIR, recursive = TRUE, showWarnings = FALSE)

## 分片并行时把 BiocParallel 限制为 1，避免与其它分片争抢核
## （本机 BiocParallel 的 register(BPPARAM, default=TRUE) 取 BPPARAM 对象）
if (NSHARDS > 1L) {
  suppressMessages(BiocParallel::register(BiocParallel::SerialParam()))
  Sys.setenv(OMP_NUM_THREADS = "1")
}

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = ""); flush.console() }

## 归档 myeloid_keep() 的髓系正则（原文照抄）
MYELOID_RE <- paste0(
  "^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif")

## --------------------------------------------------------------- 原始注释
CLU <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna/GSE178341_cluster.csv.gz"
clu <- read.csv(gzfile(CLU), check.names = FALSE)
## 已实测：h5 的 barcode 形如 C103_T_1_1_0_c1_v2_id-AAACCTGCATGCTAGT，
## 与 cluster.csv 的 sampleID **完全一致**（含 -id- 后缀），无需剥离
b2top   <- setNames(as.character(clu$clTopLevel), as.character(clu$sampleID))
b2batch <- setNames(as.character(clu$batchID), as.character(clu$sampleID))
## per-batch 细胞数（= 归档的 cells_pre_qc 分母）
pre_by_batch <- table(as.character(clu$batchID))
rm(clu); invisible(gc())

## --------------------------------------------------------------- h5 读取
gene_cache <- new.env(parent = emptyenv())

read_batch_h5 <- function(path) {
  f <- hdf5r::H5File$new(path, mode = "r")
  m <- f[["matrix"]]
  shape <- as.integer(m[["shape"]][])
  bc <- as.character(m[["barcodes"]][])
  d <- as.numeric(m[["data"]][]); i <- as.integer(m[["indices"]][])
  p <- as.numeric(m[["indptr"]][])
  if (is.null(gene_cache$genes)) {
    ## 原始 h5 有 1,818 个重名基因。归档用 `Read10X_h5(..., unique.features = TRUE)`
    ## → Seurat 自动 make.unique。本机链路没有这一步，Seurat 6 的
    ## CreateSeuratObject 会报 "Duplicate rownames not allowed"。
    ## make.unique 对**同一个** 43,113 名字向量执行，各 batch 结果一致，
    ## 因此可以安全地只算一次并缓存。
    gene_cache$genes <- make.unique(as.character(m[["features"]][["name"]][]))
  }
  ## genes_mincells 是 **0-based** 行号（numpy flatnonzero 的结果），
  ## 而 R 的行索引是 1-based —— 直接用会整体错位一行，
  ## 导致基因空间与 per-cell nFeature 计数全部错误。
  ## 这里统一 +1 转成 R 的 1-based 行索引。
  keep_g <- if ("genes_mincells" %in% names(m))
    as.integer(m[["genes_mincells"]][]) + 1L else NULL
  f$close_all()
  mat <- Matrix::sparseMatrix(i = i, p = p, x = d, dims = shape, index1 = FALSE)
  dimnames(mat) <- list(gene_cache$genes, bc)
  list(mat = mat, keep_g = keep_g)
}

## --------------------------------------------------------------- 主循环
stopifnot(dir.exists(BATCHDIR))
h5s <- sort(list.files(BATCHDIR, pattern = "\\.h5$"))
if (!length(h5s)) stop("BATCHDIR 下没有 .h5：", BATCHDIR)
batches <- sub("\\.h5$", "", h5s)
mine <- batches[(seq_along(batches) - 1L) %% NSHARDS == SHARD]
lg("分片 ", SHARD, "/", NSHARDS, "  负责 ", length(mine), " / ", length(batches), " 个 batch")

statfile <- file.path(PARTDIR, sprintf("_stats_%02d.csv", SHARD))
if (file.exists(statfile)) file.remove(statfile)

n_done <- 0
for (bi in mine) {
  hp <- file.path(BATCHDIR, paste0(bi, ".h5"))
  partf <- file.path(PARTDIR, paste0(bi, ".rds"))
  if (file.exists(partf)) { n_done <- n_done + 1L; next }
  info <- read_batch_h5(hp)
  mfull <- info$mat
  kg <- info$keep_g
  n_pre_h5 <- ncol(mfull)
  n_pre_cluster <- as.integer(pre_by_batch[bi])
  if (is.na(n_pre_cluster)) n_pre_cluster <- NA_integer_

  ## per-batch min.cells=3 基因过滤（归档 CreateSeuratObject(sub, min.cells=3)）
  if (!is.null(kg) && length(kg) < nrow(mfull)) {
    mfilt <- mfull[kg, , drop = FALSE]
  } else {
    mfilt <- mfull
  }
  n_g_filt <- nrow(mfilt)

  ## QC 复算（应当全部通过；用于验证 Python 端与本端口径一致）
  nfeat <- diff(mfilt@p)
  tot <- as.numeric(Matrix::colSums(mfilt))
  mt_i <- which(startsWith(toupper(rownames(mfilt)), "MT-"))
  mtv <- if (length(mt_i)) as.numeric(Matrix::colSums(mfilt[mt_i, , drop = FALSE]))
         else rep(0, ncol(mfilt))
  pct <- ifelse(tot > 0, mtv / pmax(tot, 1e-12) * 100, 0)
  qc_pass <- (nfeat > 200) & (nfeat < 6000) & (pct < 20)
  n_qc_fail <- sum(!qc_pass)

  ## doublet（归档口径：逐 batch 独立 scDblFinder，无 samples 参数）
  s <- Seurat::CreateSeuratObject(counts = mfilt, project = "GSE178341", min.cells = 0)
  sce <- as.SingleCellExperiment(s)
  set.seed(SEED)
  sce <- scDblFinder(sce)
  ok <- as.character(sce$scDblFinder.class) == "singlet"
  n_sing <- sum(ok)
  rm(sce, s); invisible(gc())

  ## 髓系筛选（clTopLevel 正则，归档 provided 路径）
  top <- unname(b2top[colnames(mfull)]); top[is.na(top)] <- ""
  sel <- ok & grepl(MYELOID_RE, top, ignore.case = TRUE)
  n_my <- sum(sel)

  if (n_my > 0) {
    ## 保留全基因空间（归档 qc_by_sample 末尾不改基因空间）
    piece <- mfull[, sel, drop = FALSE]
    saveRDS(piece, partf)
    rm(piece); invisible(gc())
  }
  rm(mfull, mfilt); invisible(gc())

  st <- data.frame(batchID = bi, n_pre = n_pre_h5, n_pre_cluster = n_pre_cluster,
                   n_gene_filt = n_g_filt, n_post_qc = n_pre_h5,
                   n_qc_fail = n_qc_fail, n_singlet = n_sing, n_my = n_my,
                   stringsAsFactors = FALSE)
  if (file.exists(statfile)) {
    old <- read.csv(statfile, stringsAsFactors = FALSE)
    st <- rbind(old, st)
  }
  write.csv(st, statfile, row.names = FALSE)
  lg(sprintf("  %-28s pre=%6d qc=%6d sing=%6d my=%5d  genes=%d",
             bi, n_pre_h5, n_pre_h5 - n_qc_fail, n_sing, n_my, n_g_filt))
}

lg("分片 ", SHARD, " 完成：新处理 ", length(mine) - n_done, " 个 batch")
