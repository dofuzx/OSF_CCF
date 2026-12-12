#!/usr/bin/env Rscript
# =============================================================================
# P1 —— 本机重建 M2 整合对象到 Harmony 步骤（供 kBET 前后对比复算）
#
# 为什么需要重建
# -----------------------------------------------------------------------------
# 归档 M2b_integrated_myeloid.rds 只存在于集群容器 checkpoint
# （/workspace/M2_objects/），本机与 F 盘归档均无该对象；
# 而 P1 需要的「Harmony 前 vs 后」kBET 对比中，pre-Harmony 值在归档中
# 从未被产出过（归档仅记录 post-Harmony = 0.6311）。
#
# 本脚本从 F 盘归档的原始数据重建：
#   Stage A（M2a 等价）：7 个数据集 → QC → 髓系提取 → myeloid_<ds>.rds
#   Stage B（M2b 前段）：merge → Normalize → HVG(2000) → Scale → PCA(30) → Harmony
#   输出：M2b_reduced_harmony.rds（含 metadata + pca + harmony 嵌入 + counts）
#
# 与归档的差异（已在交付说明中标注）
# -----------------------------------------------------------------------------
#   1) 归档 M2b_run.R 的 kBET 采样点位于 RunHarmony 之后、RunUMAP/FindAllMarkers 之前，
#      本脚本同样止步于 Harmony —— 因此 kBET 输入域与归档等价，且避开了最耗内存的
#      FindAllMarkers。
#   2) scDblFinder 默认关闭（--dblfinder on 可开启）。归档 05_supplementrun 记录
#      “省内存重建”未复现归档门控（99/2 vs 1,313/261），说明在本机复刻全量 M2a
#      会偏离；此处以相同 QC 阈值重建髓系域，并在输出中给出与归档的细胞数对照。
#   3) GSE178341 改为 h5py 分块预筛（见 prep_gse178341.py）：本机 15.8 GB 内存
#      无法承受 Read10X_h5 的 26 GB 峰值。
#
# 用法
# -----------------------------------------------------------------------------
#   Rscript P1_rebuild_harmony.R [DATADIR] [OUTDIR] [--dblfinder on|off] [seed]
#
#   DATADIR 默认 F 盘归档 00_experiment/01_data/scrna（只读）
#   OUTDIR  默认 D 盘 .../P1/_rebuild
# =============================================================================

suppressMessages({
  library(Seurat); library(harmony); library(data.table); library(Matrix)
})
set.seed(20261122)

args <- commandArgs(trailingOnly = TRUE)
DATADIR <- if (length(args) >= 1) args[1] else
  "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna"
OUTDIR  <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
dbl_flag <- if (length(args) >= 3) args[3] else "--dblfinder"
USE_DBLFINDER <- grepl("^on$", dbl_flag)
SEED <- if (length(args) >= 4) as.integer(args[4]) else 20261122
set.seed(SEED)

DECOMP <- file.path(OUTDIR, "_decomp")   # 本地已解压的大文件（避免反复 gzip 解压）
OBJDIR <- file.path(OUTDIR, "objects")
LOGDIR <- file.path(OUTDIR, "logs")
dir.create(OBJDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOGDIR, recursive = TRUE, showWarnings = FALSE)
LOGF <- file.path(LOGDIR, "rebuild_run.log")

lg <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""))
  cat(msg, "\n"); cat(msg, "\n", file = LOGF, append = TRUE); flush.console()
}

lg("=== M2 重建开始 ===")
lg("DATADIR = ", DATADIR)
lg("OUTDIR  = ", OUTDIR)
lg("scDblFinder = ", USE_DBLFINDER, "  seed = ", SEED)
lg("Seurat version: ", as.character(packageVersion("Seurat")))

DATASETS <- c("GSE178341", "GSE132465", "GSE144735", "GSE146771",
              "GSE231559", "GSE245552", "GSE192935")

## =============================================================================
## Stage A —— M2a 等价：QC + 双细胞 + 髓系提取
## =============================================================================

qc_by_sample <- function(counts, dataset, sample_vec, anno = NULL, use_dbl = USE_DBLFINDER) {
  samples <- unique(sample_vec)
  keep_cols <- character(); pre <- qc1 <- qc2 <- 0
  for (sm in samples) {
    cols <- which(sample_vec == sm)
    pre <- pre + length(cols)
    sub <- counts[, cols, drop = FALSE]
    s <- CreateSeuratObject(counts = sub, project = dataset, min.cells = 3)
    if (ncol(s) < 10) next
    s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")
    s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
    qc1 <- qc1 + ncol(s)
    if (ncol(s) < 10) next
    if (use_dbl && requireNamespace("scDblFinder", quietly = TRUE)) {
      sce <- as.SingleCellExperiment(s)
      sce <- scDblFinder(sce)
      ok <- as.character(sce$scDblFinder.class) == "singlet"
      qc2 <- qc2 + sum(ok)
      keep_cols <- c(keep_cols, colnames(s)[ok])
    } else {
      qc2 <- qc2 + ncol(s)
      keep_cols <- c(keep_cols, colnames(s))
    }
    rm(s, sub); invisible(gc())
  }
  counts <- counts[, keep_cols, drop = FALSE]
  if (!is.null(anno)) {
    common <- intersect(colnames(counts), rownames(anno))
    counts <- counts[, common, drop = FALSE]
  }
  list(counts = counts,
       stats = data.frame(dataset = dataset, cells_pre_qc = pre,
                          cells_post_qc = qc1, cells_post_dbl = qc2))
}

myeloid_keep <- function(s) {
  ann <- NULL
  for (cn in c("Cell_type", "clTopLevel", "Global_Cluster")) {
    if (cn %in% names(s@meta.data)) ann <- as.character(s@meta.data[[cn]])
  }
  sel <- rep(FALSE, ncol(s))
  if (!is.null(ann)) sel <- grepl("^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif",
                                  ann, ignore.case = TRUE)
  src <- "provided"
  if (sum(sel) < 100) {                     # marker-based fallback
    g <- list(mac = c("LYZ", "S100A8", "S100A9", "CD68", "CD14", "FCN1", "C1QA",
                      "C1QB", "LST1", "TYROBP", "AIF1", "MSR1"),
              epi = c("EPCAM", "KRT8", "KRT18", "KRT19", "MUC2", "CEACAM5"),
              lym = c("CD3D", "CD3E", "MS4A1", "NKG7", "CD8A", "IL7R"))
    g <- lapply(g, function(x) intersect(x, rownames(s)))
    sc <- sapply(g, function(x) colMeans(LayerData(s, layer = "counts")[x, , drop = FALSE]))
    sel <- sc[, "mac"] > pmax(sc[, "epi"], sc[, "lym"]) & sc[, "mac"] > 0.5
    src <- "marker"
  }
  list(cells = colnames(s)[sel], source = src, n = sum(sel))
}

process_dataset <- function(counts, dataset, sample_vec, anno = NULL, pre_qced = FALSE) {
  rdsf <- file.path(OBJDIR, paste0("myeloid_", dataset, ".rds"))
  stf  <- file.path(OBJDIR, paste0("stats_", dataset, ".rds"))
  if (file.exists(rdsf)) {
    lg("[skip] ", dataset, " 已存在：", rdsf)
    return(if (file.exists(stf)) readRDS(stf) else NULL)
  }
  if (pre_qced) {
    # 上游已按同一阈值完成 QC（见 prep_gse178341.py），此处不再重复 QC
    q <- list(counts = counts,
              stats = data.frame(dataset = dataset, cells_pre_qc = ncol(counts),
                                 cells_post_qc = ncol(counts), cells_post_dbl = NA))
    if (!is.null(anno)) {
      common <- intersect(colnames(counts), rownames(anno))
      counts <- counts[, common, drop = FALSE]
    }
  } else {
    q <- qc_by_sample(counts, dataset, sample_vec, anno)
    counts <- q$counts
  }
  s <- CreateSeuratObject(counts = counts, project = dataset, min.cells = 3)
  s$dataset <- dataset
  s$sample_id <- sample_vec[colnames(s)]
  if (!is.null(anno)) {
    md <- anno[colnames(s), , drop = FALSE]
    for (cn in colnames(md)) s[[cn]] <- md[[cn]]
  }
  mk <- myeloid_keep(s)
  s_m <- subset(s, cells = mk$cells)
  st <- q$stats
  st$myeloid_cells <- ncol(s_m); st$myeloid_source <- mk$source
  saveRDS(s_m, rdsf); saveRDS(st, stf)
  lg("[done] ", dataset, ": pre=", st$cells_pre_qc, " postQC=", st$cells_post_qc,
     " postDbl=", st$cells_post_dbl, " myeloid=", st$myeloid_cells,
     " (", st$myeloid_source, ")")
  rm(s, s_m); invisible(gc())
  st
}

## 分块读 genes × cells 的 TSV。
##
## 性能/内存要点（本机实测）：
##   1) **必须先解压到本地磁盘**。gzip 的 TSV 每次 fread 都要完整解压一遍，
##      实测解压后逐块读仅 6.2 MB/s，单个 GSE132465 需 3 小时以上，且内存压力
##      引发大量换页（实测 104 GB 写入）。改读本地未压缩文件后为顺序读。
##   2) 块大小 2000 列。fread 带 select 仍需逐行扫描整个文件，
##      块越大扫描次数越少；2000 列 × ~25k 行的字符矩阵峰值约 0.5–1 GB，可承受。
##   3) 取消「块内转置 + 末尾再转置」的一次冗余复制（rbind 后直接 cbind）。
read_tsv_sparse <- function(path, n_lead = 1, sep = "\t", quote = "\"", block = 2000L) {
  hdr <- names(fread(path, nrows = 0, header = TRUE, sep = sep, quote = quote))
  lead <- hdr[seq_len(n_lead)]
  cell_cols <- hdr[-seq_len(n_lead)]
  chunks <- split(cell_cols, ceiling(seq_along(cell_cols) / block))
  mats <- lapply(chunks, function(cc) {
    d <- fread(path, select = c(lead, cc), header = TRUE, sep = sep, quote = quote)
    genes <- as.character(d[[lead[1]]])
    m <- Matrix::Matrix(as.matrix(d[, -(1:n_lead), with = FALSE]), sparse = TRUE)
    dimnames(m) <- list(genes, cc)
    m
  })
  out <- do.call(cbind, mats)                 # genes × cells
  rm(mats); invisible(gc())
  list(counts = out, genes = rownames(out), cells = colnames(out))
}

## 优先使用本地已解压文件；不存在则回退到归档的 .gz 原文件
local_or_gz <- function(datadir, fname, decomp_dir) {
  dec <- file.path(decomp_dir, sub("\\.gz$", "", fname))
  if (file.exists(dec)) return(dec)
  file.path(datadir, fname)
}

## 分块读取 CSC HDF5 —— 避免把整个矩阵一次性读进内存。
##
## filtered_csc.h5（GSE178341 QC 后）含 4.24 亿非零元：
##   data float64 ≈ 3.4 GB + indices int32 ≈ 1.7 GB，
##   若再经 Matrix::sparseMatrix 复制一份，峰值可达 10 GB 以上，
##   超出本机 15.8 GB / 可用 6.6 GB 的承受范围。
## 因此按列块（block 列）流式读取：每块只物化该列区间的非零元，
## 块内再按 keep 列筛选，最后 cbind 合并。
read_csc_h5_chunked <- function(path, keep_cols = NULL, block = 20000L) {
  f <- hdf5r::H5File$new(path, mode = "r")
  on.exit(f$close_all())
  m     <- f[["matrix"]]
  shape <- as.integer(m[["shape"]][])
  ## 本文件 43113 个基因中有 1918 个重名（Y_RNA 803、snoU13 464 等无信息基因），
  ## Seurat::Read10X_h5（归档所用路径）内部会 make.unique，此处显式对齐。
  genes <- make.unique(as.character(m[["features"]][["name"]][seq_len(shape[1])]))
  # 注意：本文件 /matrix/barcodes 本身是 vlen-string dataset（不是 group），
  # 且其中的值是完整 cellID（如 C103_..._id-AAACCTGCATGCTAGT），
  # 必须用 m[["barcodes"]][i] 逐段索引读取。
  barcodes <- as.character(m[["barcodes"]][seq_len(shape[2])])
  indptr <- as.numeric(m[["indptr"]][])          # 长度 = ncol + 1
  ncol_total <- shape[2]
  if (is.null(keep_cols)) keep_cols <- seq_len(ncol_total)

  pieces <- list()
  for (c0 in seq(1L, ncol_total, by = block)) {
    c1 <- min(c0 + block - 1L, ncol_total)
    lo <- as.integer(indptr[c0]); hi <- as.integer(indptr[c1 + 1L])
    if (hi > lo) {
      # indptr 为 0-based，hdf5r 的 [ ] 为 1-based 闭区间
      d <- as.numeric(m[["data"]][(lo + 1L):hi])
      i <- as.integer(m[["indices"]][(lo + 1L):hi])
      p <- as.numeric(indptr[c0:(c1 + 1L)] - indptr[c0])
      blk <- Matrix::sparseMatrix(i = i + 1L, p = p, x = d,
                                  dims = c(shape[1], c1 - c0 + 1L), index1 = FALSE)
      rm(d, i); invisible(gc())
    } else {
      blk <- Matrix::sparseMatrix(i = integer(0), p = numeric(c1 - c0 + 1L),
                                  x = numeric(0),
                                  dims = c(shape[1], c1 - c0 + 1L), index1 = FALSE)
    }
    local_keep <- which(seq(c0, c1) %in% keep_cols)
    if (length(local_keep)) pieces[[length(pieces) + 1L]] <- blk[, local_keep, drop = FALSE]
    rm(blk); invisible(gc())
  }
  if (!length(pieces)) stop("分块读取未获得任何矩阵块: ", path)
  out <- do.call(cbind, pieces); rm(pieces); invisible(gc())
  dimnames(out) <- list(genes, barcodes[keep_cols])
  list(counts = out)
}

## ------------------------------------------------------- 原始 h5 直读（QC + 髓系提取）
## 为什么不走 prep_gse178341.py 的第二遍：
##   该脚本用 h5py 可增长 dataset + gzip 写 filtered_csc.h5，
##   auto-chunking 在 shape=(0,) 上选出了极小 chunk，导致写入近乎停滞
##   （实测 20+ 分钟文件大小零增长）。改为在 R 端直接从原始 h5 分块完成
##   「QC + 髓系过滤」，只物化髓系细胞的稀疏矩阵。
##
## 内存策略：按列块读取原始 10x v3 CSC，块内计算
##   nFeature_RNA（每列非零数）/ total_counts（列和）/ percent.mt（MT- 行和），
##   套用与归档 M2a_run.R 完全相同的阈值
##   （nFeature_RNA > 200 & < 6000 & percent.mt < 20），
##   仅保留 QC 通过且 clTopLevel 命中髓系正则的列。
##   原始 h5 含 7.6 亿非零元，20000 列/块时峰值约 330 MB。
read_raw_h5_myeloid <- function(path, top_of_cell, myelo_pat,
                                block = 20000L, qc_log = NULL) {
  f <- hdf5r::H5File$new(path, mode = "r")
  on.exit(f$close_all())
  m     <- f[["matrix"]]
  shape <- as.integer(m[["shape"]][])
  ## 本文件 43113 个基因中有 1918 个重名（Y_RNA 803、snoU13 464 等无信息基因），
  ## Seurat::Read10X_h5（归档所用路径）内部会 make.unique，此处显式对齐。
  genes <- make.unique(as.character(m[["features"]][["name"]][seq_len(shape[1])]))
  # 注意：本文件 /matrix/barcodes 本身是 vlen-string dataset（不是 group），
  # 且其中的值是完整 cellID（如 C103_..._id-AAACCTGCATGCTAGT），
  # 必须用 m[["barcodes"]][i] 逐段索引读取。
  barcodes <- as.character(m[["barcodes"]][seq_len(shape[2])])
  indptr <- as.numeric(m[["indptr"]][])          # 长度 = ncol + 1
  ncol_total <- shape[2]
  mt_idx <- which(startsWith(toupper(genes), "MT-"))
  lg("  原始 h5: ", shape[1], " genes x ", ncol_total, " cells；MT- 基因 ", length(mt_idx))

  top_v <- unname(top_of_cell[barcodes])
  has_ann <- !is.na(top_v)
  is_myel <- has_ann & grepl(myelo_pat, top_v, ignore.case = TRUE)

  pieces <- list(); qc_rows <- list(); keep_glob <- integer(0)
  n_pass <- 0; n_myel_pass <- 0
  max_cols <- suppressWarnings(as.integer(Sys.getenv("P1_MAX_COLS", "")))
  ncol_eff <- if (!is.na(max_cols) && max_cols > 0) min(ncol_total, max_cols) else ncol_total
  if (ncol_eff < ncol_total)
    lg("  [调试] 仅处理前 ", ncol_eff, " 列（P1_MAX_COLS）")
  for (c0 in seq(1L, ncol_eff, by = block)) {
    c1 <- min(c0 + block - 1L, ncol_eff)
    lo <- as.integer(indptr[c0]); hi <- as.integer(indptr[c1 + 1L])
    if (hi > lo) {
      # 注意：10x v3 的 indptr 是 0-based，而 hdf5r 的 [ ] 是 1-based 闭区间，
      # 故零基偏移 [lo, hi-1] 对应 hdf5r 的 [lo+1, hi]。
      d <- as.numeric(m[["data"]][(lo + 1L):hi])
      i <- as.integer(m[["indices"]][(lo + 1L):hi])
      p <- as.numeric(indptr[c0:(c1 + 1L)] - indptr[c0])
      blk <- Matrix::sparseMatrix(i = i + 1L, p = p, x = d,
                                  dims = c(shape[1], c1 - c0 + 1L), index1 = FALSE)
      rm(d, i); invisible(gc())
    } else {
      blk <- Matrix::sparseMatrix(i = integer(0), p = numeric(c1 - c0 + 1L),
                                  x = numeric(0),
                                  dims = c(shape[1], c1 - c0 + 1L), index1 = FALSE)
    }
    nfeat <- diff(blk@p)
    tot   <- as.numeric(Matrix::colSums(blk))
    mtv   <- if (length(mt_idx)) as.numeric(Matrix::colSums(blk[mt_idx, , drop = FALSE]))
             else rep(0, c1 - c0 + 1L)
    pct_mt <- ifelse(tot > 0, mtv / pmax(tot, 1e-12) * 100, 0)
    sel <- (nfeat > 200) & (nfeat < 6000) & (pct_mt < 20)
    n_pass <- n_pass + sum(sel)
    glob_cols <- c0:(c1)
    keep_local <- which(sel & is_myel[glob_cols])
    if (length(keep_local)) {
      pieces[[length(pieces) + 1L]] <- blk[, keep_local, drop = FALSE]
      keep_glob <- c(keep_glob, glob_cols[keep_local])   # 全局列号
      n_myel_pass <- n_myel_pass + length(keep_local)
    }
    qc_rows[[length(qc_rows) + 1L]] <- data.frame(
      col = glob_cols, nFeature_RNA = nfeat, total_counts = tot,
      percent_mt = pct_mt, pass_qc = sel, is_myeloid = is_myel[glob_cols])
    rm(blk); invisible(gc())
    if (!is.null(qc_log)) qc_log(c0, c1, sum(sel), n_pass, n_myel_pass)
  }
  lg("  QC 通过 ", n_pass, "/", ncol_total, "（", round(100 * n_pass / ncol_total, 1), "%）；",
     "其中髓系 ", n_myel_pass)
  if (!length(pieces)) stop("未获得任何髓系细胞")
  out <- do.call(cbind, pieces); rm(pieces); invisible(gc())
  ## 复原列名（keep_glob 为全局列号，barcodes 在本数据集内唯一）
  dimnames(out) <- list(genes, barcodes[keep_glob])
  qcdf <- do.call(rbind, qc_rows)
  list(counts = out, qc = qcdf, n_pass = n_pass, n_myeloid = n_myel_pass)
}

read_csc_h5 <- function(path) {
  f <- hdf5r::H5File$new(path, mode = "r")
  on.exit(f$close_all())
  m <- f[["matrix"]]
  d <- m[["data"]][]; i <- m[["indices"]][]; p <- m[["indptr"]][]
  shape <- as.integer(m[["shape"]][])
  genes <- m[["features"]][["name"]][]; barcodes <- m[["barcodes"]][["name"]][]
  mat <- Matrix::sparseMatrix(i = as.integer(i) + 1L, p = as.integer(p),
                              x = as.numeric(d), dims = shape, index1 = FALSE)
  dimnames(mat) <- list(as.character(genes), as.character(barcodes))
  list(counts = mat)
}

summary_rows <- list()

## ---------------------------------------------------------------- GSE178341
if (!file.exists(file.path(OBJDIR, "myeloid_GSE178341.rds"))) {
  lg("== GSE178341 ==")
  raw_h5 <- file.path(DATADIR, "GSE178341_crc10x_full_c295v4_submit.h5")
  clu <- read.csv(gzfile(file.path(DATADIR, "GSE178341_cluster.csv.gz")), check.names = FALSE)
  ## 本数据集的 h5 barcodes 就是完整 cellID（如 C103_..._id-AAACCTGCATGCTAGT），
  ## 与 clu$sampleID 完全一致，直接以此为 key；
  ## 归档 M2a_run.R 用 sub(".*-id-", ...) 截断，但实际格式是 "_id-"（下划线），
  ## 该正则不匹配，key 仍是完整 cellID —— 语义与此处一致。
  b2sample<- setNames(clu$batchID,    clu$sampleID)
  b2top   <- setNames(clu$clTopLevel, clu$sampleID)
  b2mid   <- setNames(clu$clMidwayPr, clu$sampleID)
  ## 与归档 myeloid_keep() 相同的髓系判定正则
  myelo_pat <- "^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif"

  res <- read_raw_h5_myeloid(raw_h5, b2top, myelo_pat,
                             qc_log = function(c0, c1, sp, np, nm) {
                               lg("   [qc] ", c0, "-", c1, ": 本块通过 ", sp,
                                  " 累计通过 ", np, " 髓系累计 ", nm)
                             })
  counts <- res$counts
  write.csv(res$qc, gzfile(file.path(OUTDIR, "GSE178341_qc_stats.csv.gz")), row.names = FALSE)
  rm(res); invisible(gc())
  lg("  髓系 counts: ", nrow(counts), " genes x ", ncol(counts), " cells")

  sv  <- unname(b2sample[colnames(counts)])
  anno <- data.frame(clTopLevel = unname(b2top[colnames(counts)]),
                     clMidwayPr = unname(b2mid[colnames(counts)]),
                     row.names = colnames(counts))
  summary_rows[["GSE178341"]] <- process_dataset(counts, "GSE178341", sv,
                                                  anno = anno, pre_qced = TRUE)
  rm(counts, clu); invisible(gc())
}
## ---------------------------------------------------------------- GSE132465
if (!file.exists(file.path(OBJDIR, "myeloid_GSE132465.rds"))) {
  lg("== GSE132465 ==")
  rd <- read_tsv_sparse(local_or_gz(DATADIR, "GSE132465_raw_UMI.txt.gz", DECOMP), n_lead = 1)
  sv <- sub("_.*", "", rd$cells)
  anno <- read.delim(gzfile(file.path(DATADIR, "GSE132465_cell_annotation.txt.gz")),
                     stringsAsFactors = FALSE, row.names = 1)
  summary_rows[["GSE132465"]] <- process_dataset(rd$counts, "GSE132465", sv, anno = anno)
  rm(rd); invisible(gc())
}

## ---------------------------------------------------------------- GSE144735
if (!file.exists(file.path(OBJDIR, "myeloid_GSE144735.rds"))) {
  lg("== GSE144735 ==")
  rd <- read_tsv_sparse(local_or_gz(DATADIR, "GSE144735_raw_UMI.txt.gz", DECOMP), n_lead = 1)
  sv <- sub("_.*", "", rd$cells)
  anno <- read.delim(gzfile(file.path(DATADIR, "GSE144735_annotation.txt.gz")),
                     stringsAsFactors = FALSE, row.names = 1)
  summary_rows[["GSE144735"]] <- process_dataset(rd$counts, "GSE144735", sv, anno = anno)
  rm(rd); invisible(gc())
}

## ---------------------------------------------------------------- GSE146771 (TPM)
if (!file.exists(file.path(OBJDIR, "myeloid_GSE146771.rds"))) {
  lg("== GSE146771 ==")
  read_tpm_space <- function(path, block = 2000L) {
    hdr_row <- fread(path, nrows = 1, header = FALSE, sep = " ", quote = "\"")
    cells <- as.character(unlist(hdr_row[1, -1]))
    n <- length(cells)
    chunks <- split(seq_len(n), ceiling(seq_len(n) / block))
    mats <- lapply(chunks, function(idx) {
      d <- fread(path, header = FALSE, sep = " ", quote = "\"", select = c(1L, idx + 1L))
      genes <- as.character(d[[1]])
      m <- Matrix::Matrix(as.matrix(d[, -1, with = FALSE]), sparse = TRUE)
      dimnames(m) <- list(genes, cells[idx])
      m
    })
    out <- do.call(cbind, mats)   # genes × cells
    rm(mats); invisible(gc())
    list(counts = out, genes = rownames(out), cells = colnames(out))
  }
  rd <- read_tpm_space(local_or_gz(DATADIR, "GSE146771_10x_TPM.txt.gz", DECOMP))
  tpmM <- rd$counts
  md <- read.delim(gzfile(file.path(DATADIR, "GSE146771_10x_Metadata.txt.gz")),
                   stringsAsFactors = FALSE)
  rownames(md) <- md$CellName
  common <- intersect(rownames(md), colnames(tpmM))
  md <- md[common, ]; tpmM <- tpmM[, common]
  s <- CreateSeuratObject(counts = tpmM, project = "GSE146771")
  s$dataset <- "GSE146771"; s$TPM_based <- TRUE
  for (cn in c("Sample", "Tissue", "Platform", "Global_Cluster", "Sub_Cluster")) {
    if (cn %in% colnames(md)) s[[cn]] <- md[[cn]]
  }
  mk <- myeloid_keep(s)
  s_m <- subset(s, cells = mk$cells)
  st <- data.frame(dataset = "GSE146771", cells_pre_qc = nrow(md),
                   cells_post_qc = sum(md$filter.nUMI > 0), cells_post_dbl = NA,
                   myeloid_cells = ncol(s_m), myeloid_source = mk$source)
  saveRDS(s_m, file.path(OBJDIR, "myeloid_GSE146771.rds"))
  saveRDS(st,  file.path(OBJDIR, "stats_GSE146771.rds"))
  summary_rows[["GSE146771"]] <- st
  lg("[done] GSE146771: myeloid=", st$myeloid_cells, " (", st$myeloid_source, ")")
  rm(tpmM, md, s, s_m); invisible(gc())
}

## ---------------------------------------------------------------- GSE231559 / GSE245552
for (ds in c("GSE231559", "GSE245552")) {
  if (file.exists(file.path(OBJDIR, paste0("myeloid_", ds, ".rds")))) {
    lg("[skip] ", ds); next
  }
  lg("== ", ds, " ==")
  gsm_samples <- sort(unique(sub("_(barcodes|features|matrix)\\..*$", "",
                                 list.files(file.path(DATADIR, ds)))))
  sing <- list(); pre <- qc1 <- qc2 <- 0
  for (gs in gsm_samples) {
    samp <- sub("^GSM[0-9]+_", "", gs)
    f <- file.path(DATADIR, ds, gs)
    bc <- read.delim(paste0(f, "_barcodes.tsv.gz"), header = FALSE)[[1]]
    ft <- read.delim(paste0(f, "_features.tsv.gz"), header = FALSE)
    m <- readMM(paste0(f, "_matrix.mtx.gz"))
    rownames(m) <- make.unique(ft$V2); colnames(m) <- paste0(samp, "_", bc)
    pre <- pre + ncol(m)
    s <- CreateSeuratObject(counts = m, project = samp, min.cells = 3); rm(m); invisible(gc())
    if (ncol(s) < 10) next
    s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")
    s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
    qc1 <- qc1 + ncol(s)
    if (ncol(s) < 10) next
    if (USE_DBLFINDER && requireNamespace("scDblFinder", quietly = TRUE)) {
      sce <- as.SingleCellExperiment(s); sce <- scDblFinder(sce)
      ok <- as.character(sce$scDblFinder.class) == "singlet"
      qc2 <- qc2 + sum(ok)
    } else { ok <- rep(TRUE, ncol(s)); qc2 <- qc2 + ncol(s) }
    sing[[samp]] <- LayerData(s, layer = "counts")[, colnames(s)[ok]]
    rm(s); invisible(gc())
    lg("   ", samp, " done")
  }
  allg <- Reduce(union, lapply(sing, rownames))
  sing <- lapply(sing, function(m) {
    if (identical(rownames(m), allg)) return(m)
    mm <- Matrix(0, nrow = length(allg), ncol = ncol(m), dimnames = list(allg, colnames(m)), sparse = TRUE)
    mm[rownames(m), ] <- m; mm
  })
  counts <- do.call(cbind, sing); rm(sing); invisible(gc())
  sv2 <- sub("_.*", "", colnames(counts))
  s <- CreateSeuratObject(counts = counts, project = ds, min.cells = 3); rm(counts); invisible(gc())
  s$dataset <- ds; s$sample_id <- sv2[colnames(s)]
  mk <- myeloid_keep(s)
  s_m <- subset(s, cells = mk$cells)
  st <- data.frame(dataset = ds, cells_pre_qc = pre, cells_post_qc = qc1,
                   cells_post_dbl = qc2, myeloid_cells = ncol(s_m), myeloid_source = mk$source)
  saveRDS(s_m, file.path(OBJDIR, paste0("myeloid_", ds, ".rds")))
  saveRDS(st,  file.path(OBJDIR, paste0("stats_", ds, ".rds")))
  summary_rows[[ds]] <- st
  lg("[done] ", ds, ": myeloid=", st$myeloid_cells, " (", st$myeloid_source, ")")
  rm(s, s_m); invisible(gc())
}

## ---------------------------------------------------------------- GSE192935
if (!file.exists(file.path(OBJDIR, "myeloid_GSE192935.rds"))) {
  lg("== GSE192935 ==")
  rd <- read_tsv_sparse(local_or_gz(DATADIR, "GSE192935_RawCounts_HumanSC.csv.gz", DECOMP),
                        n_lead = 1, sep = ";")
  counts <- rd$counts
  rownames(counts) <- make.unique(rownames(counts))
  anno_cells <- colnames(counts)
  md <- read.csv(gzfile(file.path(DATADIR, "GSE192935_Metadata_HumanSC.csv.gz")),
                 sep = ";", check.names = FALSE, row.names = 1)
  md$cellkey <- make.unique(rownames(md))
  sv <- md$orig.ident[match(anno_cells, md$cellkey)]
  sv[is.na(sv)] <- "unknown"
  anno <- md[match(anno_cells, md$cellkey), , drop = FALSE]
  anno$cellkey <- NULL
  summary_rows[["GSE192935"]] <- process_dataset(counts, "GSE192935", sv, anno = anno)
  rm(rd, counts, md); invisible(gc())
}

## =============================================================================
## Stage B —— M2b 前段：merge → Normalize → HVG → Scale → PCA(30) → Harmony
##
## 内存策略（本机 15.8 GB / 可用 6.6 GB，归档为集群大内存环境）
## -----------------------------------------------------------------------------
## 归档 M2b_run.R 直接 merge(objs[[1]], objs[-1])：Seurat v5/v6 的 merge 会按
## dataset 拆分 layer 并产生副本，112K 细胞规模下峰值内存可达 counts+data 的
## 2 倍以上而 OOM。本机改为：
##   1) 稀疏矩阵层面手动 cbind（绕过 merge 的 layer 复制），逐个释放 Seurat 包装；
##   2) NormalizeData 后立即删除 counts layer（省 ~2.7 GB）；
##   3) FindVariableFeatures 显式 layer="data"（Seurat 6.0.0 默认搜 counts，
##      删 counts 后必须显式指定）；
##   4) RunHarmony 后删除 data / scale.data，保存的仅含 metadata + 嵌入。
## 语义与归档 M2b_run.R 第 38-43 行一致，仅改变内存编排方式。
## =============================================================================
lg("")
lg("=== Stage B: merge + Harmony ===")
files <- file.path(OBJDIR, paste0("myeloid_", DATASETS, ".rds"))
missing <- DATASETS[!file.exists(files)]
if (length(missing)) stop("缺少中间对象: ", paste(missing, collapse = ", "))

mem_mb <- function(tag) {
  g <- gc(FALSE)
  u <- sum(g[, 4])
  lg("  [mem] ", tag, ": R 已用 ", round(u / 1024, 2), " GB")
  invisible(u)
}

## --- 稀疏矩阵层面合并 ---
mats <- list(); cellnames_all <- character()
for (ds in DATASETS) {
  o <- readRDS(file.path(OBJDIR, paste0("myeloid_", ds, ".rds")))
  n <- ncol(o)
  mats[[ds]] <- LayerData(o, layer = "counts")
  cellnames_all <- c(cellnames_all, paste0(ds, "_", colnames(o)))
  rm(o); invisible(gc())
}
allm <- do.call(cbind, mats); rm(mats); invisible(gc())
colnames(allm) <- cellnames_all
lg("  merged matrix: ", nrow(allm), " genes x ", ncol(allm), " cells")
mem_mb("after cbind")

s <- CreateSeuratObject(counts = allm, project = "merged", min.cells = 3)
rm(allm); invisible(gc())
s$dataset <- sub("_.*$", "", colnames(s))
lg("  datasets: ", paste(sprintf("%s=%d", DATASETS,
    vapply(DATASETS, function(d) sum(s$dataset == d), 0)), collapse = ", "))
lg("  merged cells = ", ncol(s))
write.csv(data.frame(cell = colnames(s), dataset = s$dataset),
          file.path(OUTDIR, "merged_cell_dataset.csv"))
mem_mb("after Seurat obj")

t0 <- Sys.time()
lg("  NormalizeData ...")
s <- NormalizeData(s, verbose = FALSE)
mem_mb("after NormalizeData")
s[["RNA"]]$counts <- NULL          # 释放 counts（约 2.7 GB）
invisible(gc())
mem_mb("after del counts")

lg("  FindVariableFeatures(2000, layer=data) ...")
s <- FindVariableFeatures(s, nfeatures = 2000, layer = "data", verbose = FALSE)
lg("    variable features = ", length(VariableFeatures(s)))
lg("  ScaleData ...")
s <- ScaleData(s, verbose = FALSE)
mem_mb("after ScaleData")
lg("  RunPCA(npcs=30) ...")
s <- RunPCA(s, npcs = 30, verbose = FALSE)
mem_mb("after RunPCA")
lg("  RunHarmony(group.by.vars=dataset) ...")
s <- RunHarmony(s, group.by.vars = "dataset", verbose = FALSE)
mem_mb("after RunHarmony")

## 聚类：归档 M2b_run.R 在 Harmony 后做 RunUMAP + FindNeighbors + FindClusters(res=0.5)，
## 归档 P1 补跑的 cLISI(cluster) 依赖这一簇标签。这里在删除 data layer **之前** 完成，
## 因为 FindNeighbors 需要表达矩阵；失败不阻断主流程（cLISI 退化为 NA）。
lg("  FindNeighbors + FindClusters(resolution=0.5) ...")
cluster_ok <- tryCatch({
  s <- FindNeighbors(s, reduction = "harmony", dims = 1:30, verbose = FALSE)
  s <- FindClusters(s, resolution = 0.5, verbose = FALSE)
  lg("    clusters = ", length(unique(s$seurat_clusters)))
  TRUE
}, error = function(e) { lg("    !! 聚类失败：", conditionMessage(e)); FALSE })
mem_mb("after clustering")

lg("  Stage B 用时 ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " 分钟")

## ---------------------------------------------------------------- 保存精简对象
for (lay in c("data", "scale.data")) {
  try(s[["RNA"]][[lay]] <- NULL, silent = TRUE)
}
invisible(gc())
saveRDS(s, file.path(OUTDIR, "M2b_reduced_harmony.rds"))
logm <- list(
  n_cells = ncol(s), n_genes = nrow(s),
  datasets = sort(unique(as.character(s$dataset))),
  per_dataset = as.data.frame(table(s$dataset)),
  reductions = names(s@reductions),
  emb_dims = list(pca = ncol(Embeddings(s, "pca")), harmony = ncol(Embeddings(s, "harmony"))),
  n_clusters = if (cluster_ok) length(unique(s$seurat_clusters)) else NA,
  use_dblfinder = USE_DBLFINDER, seed = SEED,
  protocol = "复刻归档 M2b_run.R 第 38-43 行（Normalize→HVG2000→Scale→PCA30→Harmony）",
  memory_strategy = "稀疏矩阵层面 cbind（绕过 merge layer 复制）+ 分阶段删除 counts/data/scale.data",
  note = "止步于 Harmony：归档 kBET 采样点亦位于 RunHarmony 之后、UMAP/聚类之前",
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
writeLines(as.character(jsonlite::toJSON(logm, auto_unbox = TRUE, pretty = TRUE, na = "null")),
           file.path(OUTDIR, "rebuild_summary.json"), useBytes = TRUE)

lg("[saved] ", file.path(OUTDIR, "M2b_reduced_harmony.rds"))
lg("=== 重建完成 ===")
