#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_text2h5.R —— 把 4 个文本矩阵数据集转成 10x v3 风格 CSC HDF5
#
# 为什么不直接用 R 的 read_tsv_sparse
# -----------------------------------------------------------------------------
# 归档 M2a_run.R：
#     m <- Matrix(t(as.matrix(d[, -(1:n_lead), with = FALSE])), sparse = TRUE)
# 先转成 **dense 矩阵**再稀疏化。GSE132465 有 33,695 genes × 63,689 cells，
# 单块 2000 列的 dense 即 ≈540 MB；本机（15.8 GB）实测出现 100+ GB 换页而停滞。
# 本脚本改为按列块 fread(select=) 读取，块内构造稀疏矩阵，**只保留目标细胞**。
#
# 关键正确性发现 —— GSE146771 列对齐
# -----------------------------------------------------------------------------
# GSE146771_10x_TPM.txt：表头 43,817 个细胞名（**无 corner 字段**），
# 数据行 43,818 个字段（第 1 字段是基因名，其后 43,817 个是数值）。
# 归档 read_tpm_space() 用 fread(header=FALSE) 取第一行的 [1,-1] 作 cell 名
# （丢掉第 1 个名字），再用 select = c(1L, idx+1L) 取数值列
# → **所有细胞与其表达值整体错位一列**。
# 本脚本用 metadata 的 filter.nGene 逐列校验：正确对齐 shift=0
# （827 个抽查列 mean|err| = 0.000；shift=±1 时 mean|err| ≈ 293~306）。
# 校验固化为 verify_alignment()，不通过即中止。
#
# 髓系判定（与归档 myeloid_keep 完全一致）
# -----------------------------------------------------------------------------
#   优先用注释列，依次尝试 Cell_type / clTopLevel / Global_Cluster
#   （注意：归档是 for 循环不 break，**最后一个命中的列生效**）：
#     GSE132465 / GSE144735 : Cell_type == "Myeloids"        （6,769 / 2,676）
#     GSE146771              : Global_Cluster == "Myeloid cell"（12,625）
#     GSE192935              : 三列皆无 → marker 兜底
#   marker 兜底（归档原式）：mac 均值 > max(epi, lym) 且 mac 均值 > 0.5
#
# 输出（每个数据集）
#   <ds>_csc.h5    10x v3 风格 CSC HDF5（/matrix/{data,indices,indptr,shape,
#                  barcodes,features/name}）
#   <ds>_qc.csv    每细胞 QC 统计
#
# 用法: Rscript P1_stageA_text2h5.R [DATADIR] [OUTDIR]
# =============================================================================
suppressMessages({library(data.table); library(Matrix); library(hdf5r)})

args <- commandArgs(trailingOnly = TRUE)
DATA <- if (length(args) >= 1) args[1] else
  "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna"
OUTDIR <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5"
DECOMP <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/_decomp"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

MYELO_PAT <- "^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif"
BLOCK <- 1500L

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""), "\n"); flush.console() }

## ---------------------------------------------------------------- 注释读取
anno_myeloid <- function(path, col) {
  d <- fread(path, sep = "\t", header = TRUE, colClasses = "character")
  key <- if ("Index" %in% names(d)) "Index" else "CellName"
  hit <- grepl(MYELO_PAT, d[[col]], ignore.case = TRUE)
  list(cells = d[[key]][hit], n = sum(hit), total = nrow(d))
}

## ---------------------------------------------------------------- 对齐校验
verify_alignment <- function(md_path, nz_col, cells, nz_by_col, shift = 0L) {
  md <- fread(md_path, sep = "\t", header = TRUE, colClasses = "character")
  key <- if ("CellName" %in% names(md)) "CellName" else "Index"
  idx <- match(cells, md[[key]])
  ok <- !is.na(idx) & md[[nz_col]][idx] != ""
  j <- which(ok)[seq(1, sum(ok), by = 53)]
  errs <- abs(nz_by_col[j] - as.integer(md[[nz_col]][idx[j]]))
  c(mean = mean(errs), median = median(errs), n = length(errs))
}

## ---------------------------------------------------------------- 写 h5
write_csc_h5 <- function(m, path) {
  ## 注意：此处不能用 on.exit(h$close_all())。
  ## 后面还要以「只读」方式重开同一文件做写后校验，
  ## on.exit 的求值时机会让写句柄先被关闭，报 "id is invalid"。
  ## 因此全部改为显式 close。
  h <- hdf5r::H5File$new(path, mode = "w")
  g <- h$create_group("matrix")
  g$create_dataset("data", as.numeric(m@x))
  g$create_dataset("indices", as.integer(m@i))
  g$create_dataset("indptr", as.numeric(m@p))
  g$create_dataset("shape", as.integer(dim(m)))
  g$create_dataset("barcodes", as.character(colnames(m)))
  ft <- g$create_group("features")
  ft$create_dataset("name", as.character(rownames(m)))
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

## ---------------------------------------------------------------- marker 兜底
marker_myeloid <- function(cnt) {
  mac <- c("LYZ", "S100A8", "S100A9", "CD68", "CD14", "FCN1", "C1QA", "C1QB",
           "LST1", "TYROBP", "AIF1", "MSR1")
  epi <- c("EPCAM", "KRT8", "KRT18", "KRT19", "MUC2", "CEACAM5")
  lym <- c("CD3D", "CD3E", "MS4A1", "NKG7", "CD8A", "IL7R")
  g <- list(mac = intersect(mac, rownames(cnt)),
            epi = intersect(epi, rownames(cnt)),
            lym = intersect(lym, rownames(cnt)))
  sc <- sapply(g, function(x) colMeans(cnt[x, , drop = FALSE]))
  sel <- sc[, "mac"] > pmax(sc[, "epi"], sc[, "lym"]) & sc[, "mac"] > 0.5
  list(sel = sel, sizes = sapply(g, length))
}

## ---------------------------------------------------------------- 主转换
convert_text <- function(src, out_h5, sep, target_cells = NULL, anno = NULL,
                         qc_out = NULL, block = BLOCK, use_marker = FALSE) {
  t0 <- Sys.time()
  hdr <- names(fread(src, nrows = 0, header = TRUE, sep = sep))
  lead <- hdr[1]
  ## GSE146771 的表头 cell 名带双引号（fread 未剥离），统一去引号
  ## 以便与 metadata 的 CellName 对齐
  cell_names <- gsub('"', "", hdr[-1], fixed = TRUE)
  n_cells_all <- length(cell_names)
  lg("  表头 ", length(hdr), " 字段 -> 细胞 ", n_cells_all)

  keep_cells <- if (is.null(target_cells)) cell_names else cell_names[cell_names %in% target_cells]
  if (!length(keep_cells)) stop("无目标细胞")
  keep_pos <- match(keep_cells, cell_names)
  lg("  解析细胞 ", length(keep_cells), " / ", n_cells_all)

  chunks <- split(seq_along(keep_pos), ceiling(seq_along(keep_pos) / block))
  pieces <- list(); genes <- NULL
  nfeat_all <- integer(0); tot_all <- numeric(0); mt_all <- numeric(0)
  keep_cells_all <- character(0)

  for (ci in seq_along(chunks)) {
    cc <- chunks[[ci]]
    d <- fread(src, select = c(lead, cell_names[keep_pos[cc]]), header = TRUE, sep = sep)
    if (is.null(genes)) genes <- as.character(d[[lead]])
    m <- Matrix::Matrix(as.matrix(d[, -1, with = FALSE]), sparse = TRUE)
    dimnames(m) <- list(genes, cc)
    mt_i <- which(startsWith(toupper(genes), "MT-"))
    nfeat_all <- c(nfeat_all, diff(m@p))
    tot_all   <- c(tot_all, as.numeric(Matrix::colSums(m)))
    mt_all    <- c(mt_all, if (length(mt_i)) as.numeric(Matrix::colSums(m[mt_i, , drop = FALSE]))
                          else rep(0, ncol(m)))
    keep_cells_all <- c(keep_cells_all, keep_cells[cc])
    pieces[[ci]] <- m
    rm(d, m); invisible(gc())
    if (ci %% 5 == 0 || ci == length(chunks))
      lg("    [read] 块 ", ci, "/", length(chunks))
  }
  lg(sprintf("  读取完成 %.1fs", as.numeric(Sys.time() - t0, units = "secs")))

  cnt <- do.call(cbind, pieces); rm(pieces); invisible(gc())
  dimnames(cnt) <- list(genes, keep_cells_all)
  lg("  矩阵 ", paste(dim(cnt), collapse = "x"), " nnz ", format(length(cnt@x), big.mark = ","))

  ## 对齐校验
  if (!is.null(anno)) {
    lg("  [对齐校验] 计算全表头每列非零数 ...")
    fc <- split(seq_len(n_cells_all), ceiling(seq_len(n_cells_all) / 4000L))
    fnz <- integer(n_cells_all)
    for (cc in fc) {
      d <- fread(src, select = c(lead, cell_names[cc]), header = TRUE, sep = sep)
      fnz[cc] <- diff(Matrix::Matrix(as.matrix(d[, -1, with = FALSE]), sparse = TRUE)@p)
      rm(d); invisible(gc())
    }
    r <- verify_alignment(anno$md_path, anno$nz_col, cell_names, fnz, shift = anno$shift)
    lg("  [对齐校验 shift=", anno$shift, "] n=", r[["n"]],
       " mean|err|=", signif(r[["mean"]], 4), " median=", r[["median"]])
    if (r[["mean"]] > 1e-6)
      stop(sprintf("对齐校验失败：mean|err|=%s", r[["mean"]]))
  }

  ## QC（归档阈值：nFeature 200-6000, percent.mt < 20）
  pct_mt <- ifelse(tot_all > 0, mt_all / pmax(tot_all, 1e-12) * 100, 0)
  qc <- (nfeat_all > 200) & (nfeat_all < 6000) & (pct_mt < 20)
  lg("  QC 通过 ", sum(qc), "/", length(qc))

  ## 髓系选择
  if (use_marker) {
    cc_qc <- cnt[, qc, drop = FALSE]
    mk <- marker_myeloid(cc_qc)
    lg("  marker 基因数 mac/epi/lym = ", paste(mk$sizes, collapse = "/"),
       " -> 髓系 ", sum(mk$sel), "/", ncol(cc_qc))
    sel <- qc; sel[qc] <- mk$sel
  } else {
    sel <- qc
    lg("  注释筛选髓系（QC 后）")
  }
  out <- cnt[, sel, drop = FALSE]
  dimnames(out) <- list(genes, keep_cells_all[sel])
  lg("  最终 ", paste(dim(out), collapse = "x"), " nnz ", format(length(out@x), big.mark = ","))

  if (!is.null(qc_out))
    write.csv(data.frame(cell = keep_cells_all, nFeature_RNA = nfeat_all,
                         total_counts = tot_all, percent_mt = pct_mt,
                         qc_pass = qc, myeloid = sel), qc_out, row.names = FALSE)
  write_csc_h5(out, out_h5)
  lg("  写出 ", out_h5, " (", round(file.size(out_h5) / 1e6, 1), " MB)")
  invisible(list(genes = genes, cells = keep_cells_all[sel], n = sum(sel)))
}

## =============================================================================
lg("=== 文本矩阵 -> CSC h5 ===")
lg("DATA = ", DATA); lg("OUTDIR = ", OUTDIR)

if (!file.exists(file.path(OUTDIR, "GSE132465_csc.h5"))) {
  lg("== GSE132465 ==")
  an <- anno_myeloid(file.path(DATA, "GSE132465_cell_annotation.txt.gz"), "Cell_type")
  lg("  注释髓系命中 ", an$n, "/", an$total)
  convert_text(file.path(DECOMP, "GSE132465_raw_UMI.txt"),
               file.path(OUTDIR, "GSE132465_csc.h5"), "\t",
               target_cells = an$cells, qc_out = file.path(OUTDIR, "GSE132465_qc.csv"))
}

if (!file.exists(file.path(OUTDIR, "GSE144735_csc.h5"))) {
  lg("== GSE144735 ==")
  an <- anno_myeloid(file.path(DATA, "GSE144735_annotation.txt.gz"), "Cell_type")
  lg("  注释髓系命中 ", an$n, "/", an$total)
  convert_text(file.path(DECOMP, "GSE144735_raw_UMI.txt"),
               file.path(OUTDIR, "GSE144735_csc.h5"), "\t",
               target_cells = an$cells, qc_out = file.path(OUTDIR, "GSE144735_qc.csv"))
}

if (!file.exists(file.path(OUTDIR, "GSE146771_csc.h5"))) {
  lg("== GSE146771 ==")
  an <- anno_myeloid(file.path(DATA, "GSE146771_10x_Metadata.txt.gz"), "Global_Cluster")
  lg("  注释髓系命中 ", an$n, "/", an$total)
  ## 用 P1_stageA_tpm2tsv.py 预先转好的 TSV：
  ##   - fread 无法解析原始的「空格分隔 + 引号」文件（会把第一数据行当表头）
  ##   - 归档 read_tpm_space 对该文件存在整体错位一列的 off-by-one
  ## 转换后的 TSV 表头无引号，且数值列与 metadata CellName 逐格对齐（shift=0）
  convert_text(file.path(DECOMP, "GSE146771_10x_TPM_fixed.tsv"),
               file.path(OUTDIR, "GSE146771_csc.h5"), "\t",
               target_cells = an$cells,
               anno = list(md_path = file.path(DATA, "GSE146771_10x_Metadata.txt.gz"),
                           nz_col = "filter.nGene", shift = 0L),
               qc_out = file.path(OUTDIR, "GSE146771_qc.csv"))
}

if (!file.exists(file.path(OUTDIR, "GSE192935_csc.h5"))) {
  lg("== GSE192935 ==")
  convert_text(file.path(DECOMP, "GSE192935_RawCounts_HumanSC.csv"),
               file.path(OUTDIR, "GSE192935_csc.h5"), ";",
               target_cells = NULL, use_marker = TRUE,
               qc_out = file.path(OUTDIR, "GSE192935_qc.csv"))
}

lg("=== 全部完成 ===")
