#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_text_dbl.R —— 文本型数据集补齐 scDblFinder（归档口径）
#
# 背景
# -----------------------------------------------------------------------------
# 归档 M2a_qc_summary.csv（逐数据集）：
#   dataset      pre_qc   post_qc  post_dbl  myeloid  source
#   GSE132465    63689     63685    60892     6228    provided
#   GSE144735    27414     27407    26238     2499    provided
#   GSE192935    18008     17953    16896    16571    marker
#   GSE146771    43816     43816       NA    12625    provided
#
# 本脚本之前的 P1_stageA_text2h5.R 只做了「注释预筛 + QC」，**没有跑
# scDblFinder**，因此髓系细胞数系统性偏高：
#   GSE132465  6769（应 6228）    GSE144735  2676（应 2499）
#   GSE192935  17626（应 16571）  GSE146771  12625（已吻合，因归档该集
#                                             走 TPM 分支、不做 doublet）
# 差值 -541 / -177 / -1,055 恰好等于归档 post_qc→post_dbl 的 doublet 移除量。
#
# 本脚本按归档 M2a_run.R 的 qc_by_sample() **逐样本**补齐：
#   CreateSeuratObject(sub, min.cells=3) → percent.mt
#   → subset(nFeature>200 & <6000 & percent.mt<20) → scDblFinder → singlet
# 然后数据集级 CreateSeuratObject(min.cells=3) → myeloid_keep（provided 或 marker）。
#
# 用法: Rscript P1_stageA_text_dbl.R <DATASET> [DATADIR] [DECOMPDIR] [OUTDIR]
#   DATASET ∈ {GSE132465, GSE144735, GSE192935}
# 三个数据集相互独立，可并行跑三个进程。
# =============================================================================
suppressMessages({library(Seurat); library(scDblFinder); library(data.table);
                  library(Matrix); library(hdf5r)})
set.seed(20261122)

args <- commandArgs(trailingOnly = TRUE)
DS    <- if (length(args) >= 1) args[1] else stop("需要指定数据集名")
DATA  <- if (length(args) >= 2) args[2] else
  "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna"
DECOMP <- if (length(args) >= 3) args[3] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/_decomp"
OUTDIR <- if (length(args) >= 4) args[4] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5_dbl"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""), "\n"); flush.console() }
MYELO_PAT <- "^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif"
BLOCK <- 1500L

## ---------------------------------------------------------------- 配置
cfg <- switch(DS,
  GSE132465 = list(
    src = file.path(DECOMP, "GSE132465_raw_UMI.txt"), sep = "\t",
    anno = file.path(DATA, "GSE132465_cell_annotation.txt.gz"),
    anno_col = "Cell_type", use_marker = FALSE,
    sample_fun = function(c) sub("_.*", "", c)),
  GSE144735 = list(
    src = file.path(DECOMP, "GSE144735_raw_UMI.txt"), sep = "\t",
    anno = file.path(DATA, "GSE144735_annotation.txt.gz"),
    anno_col = "Cell_type", use_marker = FALSE,
    sample_fun = function(c) sub("_.*", "", c)),
  GSE192935 = list(
    src = file.path(DECOMP, "GSE192935_RawCounts_HumanSC.csv"), sep = ";",
    anno = file.path(DATA, "GSE192935_Metadata_HumanSC.csv.gz"),
    anno_col = NULL, use_marker = TRUE,
    sample_fun = NULL),
  stop("未知数据集: ", DS))
lg("=== ", DS, " 补齐 doublet ===")
lg("src = ", cfg$src)

## ---------------------------------------------------------------- 写 h5
write_csc_h5 <- function(m, path) {
  h <- hdf5r::H5File$new(path, mode = "w")
  g <- h$create_group("matrix")
  g$create_dataset("data", as.numeric(m@x))
  g$create_dataset("indices", as.integer(m@i))
  g$create_dataset("indptr", as.numeric(m@p))
  g$create_dataset("shape", as.integer(dim(m)))
  g$create_dataset("barcodes", as.character(colnames(m)))
  ft <- g$create_group("features")
  ft$create_dataset("name", as.character(rownames(m)))
  h$flush(); h$close_all()
  chk <- hdf5r::H5File$new(path, mode = "r"); mg <- chk[["matrix"]]
  need <- c("data","indices","indptr","shape","barcodes")
  miss <- setdiff(need, names(mg))
  if (length(miss)) { chk$close_all(); stop("h5 缺项: ", paste(miss, collapse=",")) }
  if (!("name" %in% names(mg[["features"]]))) { chk$close_all(); stop("h5 缺 features/name") }
  chk$close_all(); invisible(NULL)
}

marker_myeloid <- function(cnt) {
  mac <- intersect(c("LYZ","S100A8","S100A9","CD68","CD14","FCN1","C1QA","C1QB",
                     "LST1","TYROBP","AIF1","MSR1"), rownames(cnt))
  epi <- intersect(c("EPCAM","KRT8","KRT18","KRT19","MUC2","CEACAM5"), rownames(cnt))
  lym <- intersect(c("CD3D","CD3E","MS4A1","NKG7","CD8A","IL7R"), rownames(cnt))
  sc <- sapply(list(mac=mac, epi=epi, lym=lym),
               function(x) Matrix::colMeans(cnt[x, , drop=FALSE]))
  list(sel = sc[,"mac"] > pmax(sc[,"epi"], sc[,"lym"]) & sc[,"mac"] > 0.5,
       sizes = c(length(mac), length(epi), length(lym)))
}

## ---------------------------------------------------------------- 读全矩阵
t0 <- Sys.time()
hdr <- names(fread(cfg$src, nrows = 0, header = TRUE, sep = cfg$sep))
lead <- hdr[1]
cell_names <- gsub('"', "", hdr[-1], fixed = TRUE)
n_cells_all <- length(cell_names)
lg("  表头 ", length(hdr), " 字段 -> 细胞 ", n_cells_all)

chunks <- split(seq_along(cell_names), ceiling(seq_along(cell_names) / BLOCK))
pieces <- list(); genes <- NULL
for (ci in seq_along(chunks)) {
  cc <- chunks[[ci]]
  d <- fread(cfg$src, select = c(lead, cell_names[cc]), header = TRUE, sep = cfg$sep)
  if (is.null(genes)) genes <- as.character(d[[lead]])
  m <- Matrix::Matrix(as.matrix(d[, -1, with = FALSE]), sparse = TRUE)
  dimnames(m) <- list(genes, cc)
  pieces[[ci]] <- m
  rm(d, m); invisible(gc())
  if (ci %% 5 == 0 || ci == length(chunks))
    lg("    [read] 块 ", ci, "/", length(chunks), "  ", round(as.numeric(Sys.time()-t0, units="secs")), "s")
}
cnt <- do.call(cbind, pieces); rm(pieces); invisible(gc())
dimnames(cnt) <- list(genes, cell_names)
cnt <- Matrix::Matrix(cnt, sparse = TRUE)
rownames(cnt) <- make.unique(rownames(cnt))     # 归档 read_tsv_sparse 后同样处理
lg("  矩阵 ", paste(dim(cnt), collapse="x"), " nnz ", format(length(cnt@x), big.mark=","),
   "  读入耗时 ", round(as.numeric(Sys.time()-t0, units="secs")), "s")

## ---------------------------------------------------------------- 样本向量
anno_df <- NULL
if (DS == "GSE192935") {
  md <- read.csv(gzfile(cfg$anno), sep = ";", check.names = FALSE, row.names = 1)
  md$cellkey <- make.unique(rownames(md))
  sv <- md$orig.ident[match(cell_names, md$cellkey)]
  sv[is.na(sv)] <- "unknown"
  anno_df <- md[match(cell_names, md$cellkey), , drop = FALSE]
  anno_df$cellkey <- NULL
  rownames(anno_df) <- cell_names
} else {
  anno_df <- read.delim(gzfile(cfg$anno), stringsAsFactors = FALSE, row.names = 1)
  sv <- cfg$sample_fun(cell_names)
}
samples <- unique(sv)
lg("  样本数 ", length(samples), "  注释行 ", nrow(anno_df))

## ---------------------------------------------------------------- 逐样本 QC + doublet
keep_cols <- character(); pre <- 0L; qc1 <- 0L; qc2 <- 0L
t1 <- Sys.time()
for (si in seq_along(samples)) {
  sm <- samples[si]
  cols <- which(sv == sm)
  pre <- pre + length(cols)
  sub <- cnt[, cols, drop = FALSE]
  s <- Seurat::CreateSeuratObject(counts = sub, project = DS, min.cells = 3)
  if (ncol(s) < 10) { rm(s, sub); next }
  s[["percent.mt"]] <- Seurat::PercentageFeatureSet(s, pattern = "^MT-")
  s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
  qc1 <- qc1 + ncol(s)
  if (ncol(s) < 10) { rm(s, sub); next }
  sce <- as.SingleCellExperiment(s)
  sce <- scDblFinder(sce)
  ok <- as.character(sce$scDblFinder.class) == "singlet"
  qc2 <- qc2 + sum(ok)
  keep_cols <- c(keep_cols, colnames(s)[ok])
  rm(s, sce, sub); invisible(gc())
  if (si %% 5 == 0 || si == length(samples))
    lg(sprintf("    [sample] %2d/%d %-14s qc=%6d dbl=%6d  %.0fs",
               si, length(samples), sm, qc1, qc2, as.numeric(Sys.time()-t1, units="secs")))
}
cnt <- cnt[, keep_cols, drop = FALSE]
lg("  QC 后 ", qc1, " singlet ", qc2, "  保留 ", ncol(cnt), " 细胞")

## ---------------------------------------------------------------- 注释交集 + 数据集级 min.cells=3
common <- intersect(colnames(cnt), rownames(anno_df))
cnt <- cnt[, common, drop = FALSE]
anno_df <- anno_df[colnames(cnt), , drop = FALSE]
gcount <- tabulate(cnt@i + 1L, nbins = nrow(cnt))
keep_g <- which(gcount >= 3)
if (length(keep_g) < nrow(cnt)) {
  lg("  数据集级 min.cells=3: ", nrow(cnt), " -> ", length(keep_g), " 基因")
  cnt <- cnt[keep_g, , drop = FALSE]
}

## ---------------------------------------------------------------- myeloid_keep
if (cfg$use_marker) {
  mk <- marker_myeloid(cnt)
  sel <- mk$sel
  src <- "marker"
  lg("  marker mac/epi/lym = ", paste(mk$sizes, collapse="/"), " -> 髓系 ", sum(sel), "/", ncol(cnt))
} else {
  ann <- as.character(anno_df[[cfg$anno_col]])
  sel <- grepl(MYELO_PAT, ann, ignore.case = TRUE)
  src <- "provided"
  lg("  注释列 ", cfg$anno_col, " -> 髓系 ", sum(sel), "/", ncol(cnt))
}
out <- cnt[, sel, drop = FALSE]
lg("  最终 ", paste(dim(out), collapse="x"), " nnz ", format(length(out@x), big.mark=","))

out_h5 <- file.path(OUTDIR, paste0(DS, "_csc.h5"))
write_csc_h5(out, out_h5)
lg("  写出 ", out_h5, " (", round(file.size(out_h5)/1e6, 1), " MB)")

stats <- data.frame(dataset = DS, cells_pre_qc = pre, cells_post_qc = qc1,
                    cells_post_dbl = qc2, myeloid_cells = ncol(out),
                    myeloid_source = src, stringsAsFactors = FALSE)
write.csv(stats, file.path(OUTDIR, paste0(DS, "_qc_summary.csv")), row.names = FALSE)
lg("=== ", DS, " 完成 ===")
print(stats)
