#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_gse178341_dbl.R —— GSE178341 补齐 doublet 过滤（归档口径，v3）
#
# 归档 M2a_run.R 的 qc_by_sample() 对**每个样本**执行：
#   CreateSeuratObject(sub, min.cells=3) -> percent.mt
#   -> subset(nFeature>200 & <6000 & percent.mt<20) -> scDblFinder -> singlet
# GSE178341 共 180 个 batch（batchID），归档逐 batch 独立跑上述流程。
#
# v3 相对 v2 的修正
# -----------------------------------------------------------------------------
# F1. 【保真度·关键】scDblFinder 的输入必须是 **QC 后的子集**
#     归档顺序：subset(QC) -> as.SingleCellExperiment -> scDblFinder -> singlet
#     v2 错在：scDblFinder 跑在未过 QC 的全量细胞上，且 sel 完全不含 qc_pass，
#              相当于把 QC 不合格的细胞也放进了输出（157 个旧 part 全部作废）。
#     v3：先算 qc_pass，再对 mfilt[, qc_pass] 跑 scDblFinder，
#          sel = qc_pass & singlet & 髓系正则。
# F2. 【保真度】keep_g 的 0-based -> 1-based 转换
#     genes_mincells 由 numpy flatnonzero 产生，是 0-based 行号；
#     R 行索引是 1-based，不加 1 会整体错位一行。
#     ⚠️ 注意：R 在**启动时**解析整个脚本，运行中改文件对已启动进程无效。
#        v2 的 428 个"QC 失败"就是这么来的（跑的是旧解析）。
# F3. 【工程】stats 改为 append-only + 断点续跑
#     v2 每次启动都删掉 stats 文件；且 n_my==0 的 batch 不落 part，
#     续跑会重复计算。v3：stats 只追加、按 batchID 去重；
#     每个处理过的 batch 都落 part（0 髓系则落 0 列空矩阵），
#     续跑时"已有 part 且已有 stats 行"即跳过。
# F4. 【工程】每批次自检：h5 的细胞数必须等于 manifest 的 n_post_qc，
#     否则说明读到了被覆盖/写坏的文件，立即报错（防竞态）。
# F5. 【工程】输出 QC 失败数；h5 内本就是 QC 通过细胞，正常应为 0，
#     若 >0 则按归档 subset() 语义丢弃这些细胞并高亮告警。
#
# 归档基线: pre=370115  post_qc=252726  post_dbl=242423  myeloid=35374 (provided)
#
# 用法: Rscript P1_stageA_gse178341_dbl.R <BATCHDIR> <OUTDIR> <SHARD> <NSHARDS>
# =============================================================================
suppressMessages({
  library(Seurat); library(scDblFinder); library(Matrix); library(hdf5r)
})
SEED <- 20261122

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

## manifest 自检基准：每个 batch 的 n_post_qc（F4 防竞态）
man <- read.csv(file.path(BATCHDIR, "manifest.csv"), stringsAsFactors = FALSE)
man_post <- setNames(as.integer(man$n_post_qc), as.character(man$batchID))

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
  ## 而 R 的行索引是 1-based —— 必须 +1，否则基因空间整体错位一行。
  keep_g <- if ("genes_mincells" %in% names(m))
    as.integer(m[["genes_mincells"]][]) + 1L else NULL
  f$close_all()
  mat <- Matrix::sparseMatrix(i = i, p = p, x = d, dims = shape, index1 = FALSE)
  dimnames(mat) <- list(gene_cache$genes, bc)
  list(mat = mat, keep_g = keep_g)
}

## --------------------------------------------------------------- stats 读写（append-only）
statfile <- file.path(PARTDIR, sprintf("_stats_%02d.csv", SHARD))
STAT_COLS <- c("batchID", "n_pre", "n_pre_cluster", "n_gene_filt", "n_post_qc",
               "n_qc_fail", "n_singlet", "n_my")
read_stats <- function() {
  if (!file.exists(statfile)) return(NULL)
  st <- try(read.csv(statfile, stringsAsFactors = FALSE), silent = TRUE)
  if (inherits(st, "try-error") || !nrow(st)) return(NULL)
  st <- st[!duplicated(st$batchID), , drop = FALSE]
  for (cc in STAT_COLS) if (!cc %in% names(st)) st[[cc]] <- NA_integer_
  st[, STAT_COLS, drop = FALSE]
}
write_stats <- function(st) {
  st <- st[!duplicated(st$batchID), , drop = FALSE]
  st <- st[order(st$batchID), , drop = FALSE]
  write.csv(st, statfile, row.names = FALSE)
}

## --------------------------------------------------------------- 主循环
stopifnot(dir.exists(BATCHDIR))
h5s <- sort(list.files(BATCHDIR, pattern = "\\.h5$"))
if (!length(h5s)) stop("BATCHDIR 下没有 .h5：", BATCHDIR)
batches <- sub("\\.h5$", "", h5s)
mine <- batches[(seq_along(batches) - 1L) %% NSHARDS == SHARD]
lg("分片 ", SHARD, "/", NSHARDS, "  负责 ", length(mine), " / ", length(batches), " 个 batch")

stats_df <- read_stats()
n_skip <- 0L
n_new  <- 0L
qc_alert <- 0L

for (bi in mine) {
  hp    <- file.path(BATCHDIR, paste0(bi, ".h5"))
  partf <- file.path(PARTDIR, paste0(bi, ".rds"))
  have_stats <- !is.null(stats_df) && bi %in% stats_df$batchID
  if (file.exists(partf) && have_stats) { n_skip <- n_skip + 1L; next }
  info <- read_batch_h5(hp)
  mfull <- info$mat
  kg <- info$keep_g
  n_pre_h5 <- ncol(mfull)

  ## F4：h5 细胞数必须等于 manifest 记录的 post_qc 数，否则文件被覆盖/写坏
  exp_post <- if (bi %in% names(man_post)) man_post[[bi]] else NA_integer_
  if (!is.na(exp_post) && exp_post != n_pre_h5) {
    stop(sprintf("批次 %s 的 h5 细胞数 %d != manifest n_post_qc %d（文件可能被覆盖或写坏）",
                 bi, n_pre_h5, exp_post))
  }

  n_pre_cluster <- as.integer(pre_by_batch[bi])
  if (is.na(n_pre_cluster)) n_pre_cluster <- NA_integer_

  ## per-batch min.cells=3 基因过滤（归档 CreateSeuratObject(sub, min.cells=3)）
  if (!is.null(kg) && length(kg) < nrow(mfull)) {
    mfilt <- mfull[kg, , drop = FALSE]
  } else {
    mfilt <- mfull
  }
  n_g_filt <- nrow(mfilt)

  ## QC 复算（归档 PercentageFeatureSet + subset 的口径，在 min.cells=3 后的空间上）
  nfeat <- diff(mfilt@p)
  tot <- as.numeric(Matrix::colSums(mfilt))
  mt_i <- which(startsWith(toupper(rownames(mfilt)), "MT-"))
  mtv <- if (length(mt_i)) as.numeric(Matrix::colSums(mfilt[mt_i, , drop = FALSE]))
         else rep(0, ncol(mfilt))
  pct <- ifelse(tot > 0, mtv / pmax(tot, 1e-12) * 100, 0)
  qc_pass <- (nfeat > 200) & (nfeat < 6000) & (pct < 20)
  n_qc_fail <- sum(!qc_pass)
  if (n_qc_fail > 0) {
    qc_alert <- qc_alert + 1L
    lg("  [告警] ", bi, " QC 复算失败 ", n_qc_fail, " 个细胞（h5 内本应全为 QC 通过）")
  }

  ## doublet（归档口径：QC 通过的子集上逐 batch 独立 scDblFinder，无 samples 参数）
  sub <- mfilt[, qc_pass, drop = FALSE]
  n_sub <- ncol(sub)
  ok_sub <- rep(FALSE, n_sub)
  if (n_sub >= 10) {
    s <- Seurat::CreateSeuratObject(counts = sub, project = "GSE178341", min.cells = 0)
    sce <- as.SingleCellExperiment(s)
    set.seed(SEED)
    sce <- scDblFinder(sce)
    ok_sub <- as.character(sce$scDblFinder.class) == "singlet"
    rm(sce, s); invisible(gc())
  }
  n_sing <- sum(ok_sub)

  ## 合并到 mfull 的列空间
  ok <- logical(ncol(mfull))
  ok[which(qc_pass)] <- ok_sub

  ## 髓系筛选（clTopLevel 正则，归档 provided 路径）
  top <- unname(b2top[colnames(mfull)]); top[is.na(top)] <- ""
  sel <- ok & grepl(MYELOID_RE, top, ignore.case = TRUE)
  n_my <- sum(sel)

  ## 落盘：保留全基因空间（归档 qc_by_sample 末尾不改基因空间）
  piece <- mfull[, sel, drop = FALSE]
  saveRDS(piece, partf)
  rm(piece, sub, mfull, mfilt); invisible(gc())

  ## 统计追加（append-only）
  row <- data.frame(batchID = bi, n_pre = n_pre_h5, n_pre_cluster = n_pre_cluster,
                    n_gene_filt = n_g_filt, n_post_qc = n_pre_h5 - n_qc_fail,
                    n_qc_fail = n_qc_fail, n_singlet = n_sing, n_my = n_my,
                    stringsAsFactors = FALSE)
  stats_df <- if (is.null(stats_df)) row else rbind(stats_df, row)
  write_stats(stats_df)
  n_new <- n_new + 1L
  lg(sprintf("  %-28s pre=%6d qc=%6d sing=%6d my=%5d  genes=%d",
             bi, n_pre_h5, n_pre_h5 - n_qc_fail, n_sing, n_my, n_g_filt))
}

lg("分片 ", SHARD, " 完成：新处理 ", n_new, " 个 batch，跳过（已有 part+stats）",
   n_skip, " 个；QC 告警批次 ", qc_alert, " 个")
invisible(gc())
