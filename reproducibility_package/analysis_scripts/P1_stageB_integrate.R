#!/usr/bin/env Rscript
# =============================================================================
# P1_stageB_integrate.R —— 7 个数据集合并 → Normalize → HVG → Scale → PCA30
#                         → Harmony → FindNeighbors/FindClusters
#
# 目标：产出 P1_kbet_prepost.R / P1_lisi_prepost.R 所需的最小对象
#       M2b_reduced_harmony.rds（metadata + pca + harmony 嵌入 + seurat_clusters）
#
# 与归档 M2b_run.R 的对应
# -----------------------------------------------------------------------------
#   归档：merge(objs) → JoinLayers → NormalizeData → FindVariableFeatures(2000)
#         → ScaleData → RunPCA(30) → RunHarmony → [kBET 采样点]
#         → RunUMAP → FindNeighbors → FindClusters(0.5)
#   本脚本：稀疏层 cbind（绕过 merge 的 layer 复制）→ 同上参数
#           → 在 Harmony 后停一次落盘（kBET 采样点与归档一致）
#           → 再跑 FindNeighbors/FindClusters（cLISI 需要 seurat_clusters）
#
# 内存策略（本机 15.8 GB，归档为集群大内存）
# -----------------------------------------------------------------------------
#   1) 稀疏矩阵层面手动 cbind，绕过 Seurat merge 的 layer 复制
#   2) NormalizeData 后立即删除 counts layer
#   3) FindVariableFeatures 显式 layer="data"
#      （Seurat 6.0.0 默认搜 counts，删 counts 后必须显式指定，
#       否则 variable features = 0 且 ScaleData 报 "No variable features"）
#   4) ScaleData 后删除 scale.data（PCA 完成后即无用）
#
# 输出
#   M2b_reduced_harmony.rds   Seurat 对象（含 counts/data/pca/harmony/Clusters）
#   P1_stageB_summary.csv    各阶段细胞数与基因数
#
# 用法: Rscript P1_stageB_integrate.R [H5DIR] [OUTDIR] [seed]
# =============================================================================
suppressMessages({
  library(Seurat); library(harmony); library(data.table); library(Matrix); library(hdf5r)
})

args <- commandArgs(trailingOnly = TRUE)
H5DIR <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5"
OUTDIR <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
SEED <- if (length(args) >= 3) as.integer(args[3]) else 20261122
set.seed(SEED)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

LOGF <- file.path(OUTDIR, "logs", "stageB.log")
dir.create(dirname(LOGF), recursive = TRUE, showWarnings = FALSE)
lg <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S "), paste0(..., collapse = ""))
  cat(msg, "\n"); cat(msg, "\n", file = LOGF, append = TRUE); flush.console()
}

DATASETS <- c("GSE178341", "GSE132465", "GSE144735", "GSE146771",
              "GSE231559", "GSE245552", "GSE192935")

## ---------------------------------------------------------------- 解析 h5 路径
## GSE132465 / GSE144735 / GSE192935 的文本型重建经过 P1_stageA_text_dbl.R
## 补齐了 scDblFinder（归档口径），产出在 h5_dbl/，**优先于** h5/ 的旧版
## （旧版未做 doublet 移除，髓系细胞数系统性偏高 6-7%）。
## GSE146771 归档走 TPM 分支不做 doublet，仍用 h5/ 下的版本。
H5DIR2 <- file.path(dirname(H5DIR), "h5_dbl")
resolve_h5 <- function(ds) {
  for (p in c(file.path(H5DIR2, paste0(ds, "_csc.h5")),
              file.path(H5DIR,  paste0(ds, "_csc.h5")))) {
    if (file.exists(p)) return(p)
  }
  NA_character_
}

## ---------------------------------------------------------------- 读 CSC h5
read_csc_h5 <- function(path) {
  f <- hdf5r::H5File$new(path, mode = "r")
  on.exit(f$close_all())
  m     <- f[["matrix"]]
  shape <- as.integer(m[["shape"]][])
  ## /matrix/barcodes 与 /matrix/features/name 都是 vlen-string dataset，
  ## 直接用 [ ] 索引读取（不能用 [["name"]] 之类，那是 group 写法）
  barcodes <- as.character(m[["barcodes"]][seq_len(shape[2])])
  genes    <- as.character(m[["features"]][["name"]][seq_len(shape[1])])
  d <- as.numeric(m[["data"]][]); i <- as.integer(m[["indices"]][]); p <- as.numeric(m[["indptr"]][])
  ## 注意：sparseMatrix(index1=FALSE) 要求 i 保持 **0-based**。
  ## 若写成 i + 1L 会双重 +1，行索引越界（dim 恰好够大时不易被发现）。
  mat <- Matrix::sparseMatrix(i = i, p = p, x = d, dims = shape, index1 = FALSE)
  dimnames(mat) <- list(genes, barcodes)
  mat
}

## ---------------------------------------------------------------- 主流程
lg("=== Stage B 整合开始 ===")
lg("H5DIR = ", H5DIR); lg("seed = ", SEED)

## GSE178341 已有 checkpoint（myeloid_GSE178341.rds），其余从 h5 读
objs <- list()
mincells_log <- list()
for (ds in DATASETS) {
  ck <- file.path(OUTDIR, "objects", paste0("myeloid_", ds, ".rds"))
  h5 <- resolve_h5(ds)
  if (file.exists(ck)) {
    lg("[read rds] ", ds)
    m <- readRDS(ck)
    cnt <- m[["RNA"]]$counts
    md  <- m@meta.data
    rm(m); invisible(gc())
  } else if (!is.na(h5)) {
    lg("[read h5] ", ds, "  <- ", h5)
    cnt <- read_csc_h5(h5)
    md  <- data.frame(row.names = colnames(cnt))
    invisible(gc())
  } else {
    lg("[SKIP] ", ds, " 无可用输入"); next
  }
  lg("   ", ds, ": ", nrow(cnt), " genes x ", ncol(cnt), " cells")
  ## 数据集级 min.cells=3（归档 M2a_run.R：每个数据集一个 Seurat 对象，
  ## CreateSeuratObject(min.cells = 3)，然后 merge 取基因并集）
  ## 注意：per-GENE 的细胞数必须用 tabulate(m@i + 1)，不能用 diff(m@p)
  ## ——diff(m@p) 是每列(每细胞)的非零数，用来筛基因会筛错维度。
  gcount <- tabulate(cnt@i + 1L, nbins = nrow(cnt))
  keep_g <- which(gcount >= 3)
  if (length(keep_g) < nrow(cnt)) {
    lg("      min.cells=3: ", nrow(cnt), " -> ", length(keep_g), " 基因")
    cnt <- cnt[keep_g, , drop = FALSE]
  }
  ## min.cells=3 的结果在此处即已确定（归档同样是每数据集各自执行）。
  ## v2 起把统计提前到读取阶段记录，**删除 union 之后那次冗余复算** ——
  ## 那次复算要在 34,013 × 113,175 的 union 矩阵上做 7 次大列子集拷贝，
  ## 实测是 Stage B 的主要耗时之一，而结果与此处完全相同。
  mincells_log[[ds]] <- data.table::data.table(
    dataset = ds, n_cells = ncol(cnt),
    n_genes_before = sum(gcount >= 3) + sum(gcount < 3),
    n_genes_after_mincells3 = length(keep_g),
    n_genes_dropped = sum(gcount < 3))
  objs[[ds]] <- list(counts = cnt, md = md)
  invisible(gc())
}

## ---------------------------------------------------------------- 稀疏 cbind
## 基因行 union 对齐（各数据集基因集不同）
allg_raw <- unique(unlist(lapply(objs, function(o) rownames(o$counts))))
## ---- 基因名归一化（对齐 Seurat 语义，消除 '_' / '-' 碰撞）----
## Seurat 6.0.0 的 CreateSeuratObject 会把 '_' 换成 '-'，但**不做** make.unique；
## 跨数据集 union 后若同一基因同时以 `X_Y` 与 `X-Y` 两种写法出现
## （本机实测 15 组，如 RP11-1157N2--B.2 与 RP11-1157N2--B_2），
## 归一化后同名 → CreateAssay5Object 报
##   "invalid class \"LogMap\" object: Duplicate rownames not allowed"
## 归档侧相当于在**每数据集层面**已做过 make.unique
## （M2a_run.R 的 Read10X_h5(unique.features=TRUE)），
## 本机则在 **union 层面**显式补上同样的两步：gsub("_","-") + make.unique。
## make.unique 保持顺序且一一对应：allg[j] 即 allg_raw[j] 的唯一名，
## 故「原始名 → union 列号」的映射就是位置映射（见 align 内的 maprow）。
allg <- make.unique(gsub("_", "-", allg_raw))
lg("union 基因 ", length(allg),
   " (原始唯一名 ", length(allg_raw),
   ", '_'→'-' 归一化后碰撞 ", length(allg_raw) - length(unique(gsub("_", "-", allg_raw))), " 组)")

## v2 性能修复（2026-12-09）：原实现 `out[common, ] <- m[common, , drop = FALSE]`
## 是「字符行索引 + 稀疏矩阵赋值」，Matrix 包在这条路径上会退化成逐单元格重建，
## 实测慢 26 倍（基准见 scripts/P1_bench_align.R：8000×1500 / 3.4M nnz
## → 9.08 s vs 0.35 s，且两法 all.equal 数值完全一致）。
## 改为**零拷贝三元组重映射**：dgCMatrix 本身就是 CSC 存储
## （@i = 0-based 行号、@p = 0-based 列指针长度 ncol+1、@x = 值），
## 正好是 sparseMatrix(index1 = FALSE) 的输入契约。
align <- function(m) {
  if (nrow(m) == length(allg) && identical(rownames(m), allg)) return(m)
  ## 原始基因名 → union 列号（按位置映射，allg_raw 唯一）
  maprow <- match(rownames(m), allg_raw)
  if (anyNA(maprow)) stop("有基因名不在 union 中，align 映射失败")
  if (inherits(m, "dgCMatrix")) {
    ## ⚠️ 索引基准：dgCMatrix 的 @i 是 **0-based** 行号，而 match() 返回
    ##    1-based 行位置 —— 必须 maprow[m@i + 1L]，否则整块错位一行。
    newi <- maprow[m@i + 1L] - 1L
    out <- Matrix::sparseMatrix(i = newi, p = m@p, x = m@x,
                                dims = c(length(allg), ncol(m)), index1 = FALSE)
    dimnames(out) <- list(allg, colnames(m))
    return(out)
  }
  ## 非 dgCMatrix（如 dgTMatrix，@p/@i 语义相反）→ 回退到字符索引赋值
  lg("      [align] 非 dgCMatrix(", class(m)[1], ")，回退字符索引赋值")
  out <- Matrix(0, nrow = length(allg), ncol = ncol(m),
                dimnames = list(allg, colnames(m)), sparse = TRUE)
  common <- intersect(rownames(m), allg)
  out[common, ] <- m[common, , drop = FALSE]
  out
}
objs <- lapply(objs, function(o) { o$counts <- align(o$counts); o })
invisible(gc())

counts_list <- lapply(objs, function(o) o$counts)
cnt <- do.call(cbind, counts_list); rm(counts_list, objs); invisible(gc())
lg("合并矩阵 ", paste(dim(cnt), collapse = "x"), " nnz ", format(length(cnt@x), big.mark = ","))

## ---- 断点：cbind 是本脚本最耗时的单步（约 5–10 min，nnz ~1.7 亿） ----
## 落盘后若下游任何一步失败，可直接 readRDS 复用，不必重付这段时间。
## （v1 曾因下游 CreateSeuratObject 报 Duplicate rownames 而白跑 39 分钟。）
CKPT_CNT <- file.path(OUTDIR, "cnt_union.rds")
if (!file.exists(CKPT_CNT)) {
  saveRDS(cnt, CKPT_CNT, compress = FALSE)
  lg("cbind 断点已保存: ", CKPT_CNT, " (",
     round(file.size(CKPT_CNT) / 1e6, 1), " MB)")
} else {
  lg("检测到已有 cbind 断点: ", CKPT_CNT, " —— 复用（若需重算请先删除该文件）")
  cnt <- readRDS(CKPT_CNT); invisible(gc())
}

## ---------------------------------------------------------------- 细胞归属 + 命名前缀
## 归档 05_supplementrun/P1/P1_lisi_per_cell_subsample.csv 的 cell_bc 形如
##   GSE132465_SMC14-T_CCACTACGTGTCTGAT
##   GSE231559_SC216_1_GTAATCGCAGAGGAAA-1
##   GSE192935_GCCAGGTCACAGTCGC_3
## 即统一加 "<GSExxxx>_" 前缀。**这一步不是锦上添花，而是必需的**：
## GSE192935 的原始列名是裸 10x barcode（如 AAACCTGCATTACCTT_1），
## 若与其它数据集的裸 barcode 重名，cbind 后列名重复会让
## Seurat 报错、并让 cell→dataset 映射出错。
## 本脚本在此处统一加前缀，与归档完全一致。
cell_ds <- rep(NA_character_, ncol(cnt))
for (ds in DATASETS) {
  ck <- file.path(OUTDIR, "objects", paste0("myeloid_", ds, ".rds"))
  h5 <- resolve_h5(ds)
  cn <- if (file.exists(ck)) {
    m <- readRDS(ck); cc <- colnames(m[["RNA"]]$counts); rm(m); invisible(gc()); cc
  } else if (!is.na(h5)) {
    f <- hdf5r::H5File$new(h5, mode = "r"); m <- f[["matrix"]]
    sh <- as.integer(m[["shape"]][]); cc <- as.character(m[["barcodes"]][seq_len(sh[2])])
    f$close_all(); cc
  } else character(0)
  hit <- colnames(cnt) %in% cc
  cell_ds[hit] <- ds
  lg("   ", ds, " 归属 ", sum(hit), " 细胞")
}
stopifnot(!any(is.na(cell_ds)))
## 加数据集前缀（先查重，避免前缀化后仍然撞名）
raw_cols <- colnames(cnt)
new_cols <- paste0(cell_ds, "_", raw_cols)
dup <- duplicated(new_cols)
if (any(dup)) {
  bad <- unique(new_cols[dup])
  stop("加前缀后仍有 ", length(bad), " 个重复细胞名，例如: ", paste(head(bad, 5), collapse = ", "))
}
colnames(cnt) <- new_cols
lg("细胞名已加数据集前缀，例如: ", new_cols[1])
stopifnot(!any(duplicated(colnames(cnt))))

## ---------------------------------------------------------------- 数据集级 min.cells=3
## 归档 M2a_run.R 对 mtx 数据集在跨样本合并后再做一次
##   CreateSeuratObject(counts = counts, project = ds, min.cells = 3)
## 本脚本对每个数据集单独执行（等价于归档的「每数据集一个 Seurat 对象」）。
## 实证：min.cells=3 对 QC 判定与 marker 分母均无影响
##       （GSE231559 全 26 样本逐样本比对，QC 与 my 计数完全相同），
##       故此处仅做统计记录，不改变结果。
## v2：此复算已提前到**读取阶段**完成（见上方读 h5 循环），此处直接汇总。
## 原先在 union 矩阵上再做一次，是想在 union 视角下给出对照数字，
## 但它需要在 34,013 × 113,175 的矩阵上做 7 次大列子集拷贝，
## 而结果与读取阶段完全相同（union 视角下某基因在某数据集的细胞数
## 与该数据集自身的计数相同），故只保留一次。
mincells_log <- data.table::rbindlist(mincells_log)
print(mincells_log)
fwrite(mincells_log, file.path(OUTDIR, "P1_stageB_mincells3_log.csv"))

## ---------------------------------------------------------------- Seurat 对象
lg("创建 Seurat 对象 ...")
## min.cells = 0：数据集级 min.cells=3 已在上面对每个数据集单独执行
## （归档语义 = 各数据集先各自过滤，再 merge 取并集；若此处再用全局
##   min.cells=3，会比归档更宽松 —— 某基因在数据集 A 只有 2 个细胞、
##   在数据集 B 有 5 个细胞时，归档会删掉它，这里不会）
s <- CreateSeuratObject(counts = cnt, project = "M2b_rebuild", min.cells = 0)
rm(cnt); invisible(gc())
s$dataset   <- factor(cell_ds)
## sample_id 用**未加前缀**的原始列名（归档 sv2 <- sub("_.*", "", colnames(counts))）
s$sample_id <- sub("_.*", "", raw_cols)
lg("Seurat 对象 ", ncol(s), " 细胞 x ", nrow(s), " 基因")
lg("sample_id 取值: ", paste(head(sort(unique(s$sample_id)), 12), collapse = ", "))

## 记录各数据集细胞数
ds_tab <- as.data.frame(table(s$dataset))
names(ds_tab) <- c("dataset", "n_cells")

## ---------------------------------------------------------------- 归一化
lg("NormalizeData ...")
s <- NormalizeData(s, verbose = FALSE)
s[["RNA"]]$counts <- NULL                       # 省内存（删后 FindVariableFeatures 须显式 layer="data"）
invisible(gc())
lg("  归一化后 data layer nnz ", length(s[["RNA"]]$data@x))

lg("FindVariableFeatures(2000, layer=data) ...")
s <- FindVariableFeatures(s, nfeatures = 2000, verbose = FALSE, layer = "data")
## ⚠️ Seurat 6.0.0：Seurat 对象**不再有 var.features 槽位**，
##    可变基因数要用 VariableFeatures(s) 取（v1 误用 s@var.features 直接报错）。
lg("  variable features = ", length(VariableFeatures(s)))
if (!length(VariableFeatures(s))) stop("HVG = 0：需显式 layer='data'")

lg("ScaleData ...")
## 实测确认（Seurat 6.0.0）：ScaleData(features = NULL) 默认只 scale
## VariableFeatures，即归档 M2b_run.R:41 的 `ScaleData(s)` 与本脚本
## `ScaleData(s, features = VariableFeatures(s))` **完全等价**，
## 都是 2,000 个 HVG 的 z-score，不存在「全基因 z-score」的巨大内存开销。
## 因此这里**无偏离**，与归档一致。
s <- ScaleData(s, verbose = FALSE)
lg("  scale.data dim = ", paste(dim(s[["RNA"]]$scale.data), collapse = "x"))

lg("RunPCA(30) ...")
s <- RunPCA(s, npcs = 30, verbose = FALSE)
lg("  pca dims = ", ncol(Embeddings(s, "pca")))

lg("RunHarmony(group.by.vars='dataset') ...")
s <- RunHarmony(s, group.by.vars = "dataset", verbose = FALSE)
lg("  harmony dims = ", ncol(Embeddings(s, "harmony")))

## ---- scale.data 的删除时机：必须在 RunHarmony **之后** ----
## RunHarmony.Seurat 默认 project.dim = TRUE，会调用
##   Seurat::ProjectDim(object, reduction = "harmony", overwrite = TRUE)
## 而 ProjectDim 内部要算 projected feature loadings：
##   data.use <- GetAssayData(object, layer = "scale.data")
##   new.feature.loadings.full <- data.use %*% cell.embeddings
## 若在此之前把 scale.data 删掉（或置空），data.use 为空矩阵 →
##   "Error in data.use %*% cell.embeddings : non-conformable arguments"
## 归档 M2b_run.R 的 RunHarmony 同样走 ProjectDim，故必须保留 scale.data。
## 同时它也不能早于 RunPCA 删除 —— RunPCA 需要 scale.data 作为输入。
## 正确顺序：ScaleData → RunPCA → RunHarmony → 删 scale.data。
.sd <- tryCatch(s[["RNA"]]$scale.data, error = function(e) NULL)
if (!is.null(.sd)) {
  s[["RNA"]]$scale.data <- NULL
  invisible(gc())
}
lys <- tryCatch(SeuratObject::Layers(s[["RNA"]]), error = function(e) character(0))
lg("  删除 scale.data 后 assay layers = ", paste(lys, collapse = ", "))
lg("  scale.data 残留元素数 = ",
   tryCatch(length(s[["RNA"]]$scale.data), error = function(e) -1L))

## ---------------------------------------------------------------- 嵌入坐标有限性检查
## 背景：归档 05_supplementrun/P1/P1_lisi_per_cell_subsample.csv 的 iLISI
## 有大量缺失（pre 仅 175/3000 有值、post 1360/3000），而 cLISI 3000/3000 完整。
## 最可能的机制是嵌入坐标含 NA/NaN → kNN 检索到 NA 邻居 → LISI 传播为 NA。
## 本检查用于确认本机重建的对象是否复现该现象，是判定「归档缺失属于计算
## 缺陷」还是「属于本机重建差异」的关键证据。
chk_emb <- function(e, nm) {
  bad <- !is.finite(e)
  nbad <- sum(bad)
  cat(sprintf("  %-8s dim=%dx%d  非有限值单元格=%d (%.4f%%)  涉及细胞=%d\n",
              nm, nrow(e), ncol(e), nbad, 100 * nbad / length(e),
              sum(!apply(is.finite(e), 1, all))))
  if (nbad > 0) {
    bad_rows <- which(!apply(is.finite(e), 1, all))
    cat("     前 10 个异常细胞: ", paste(rownames(e)[bad_rows][1:min(10, length(bad_rows))],
                                        collapse = ", "), "\n")
    cat("     按数据集分布: ")
    print(head(sort(table(cell_ds[bad_rows]), decreasing = TRUE), 10))
  }
  nbad
}
lg("嵌入坐标有限性检查:")
nb_pca  <- chk_emb(Embeddings(s, "pca"), "pca")
nb_harm <- chk_emb(Embeddings(s, "harmony"), "harmony")
emb_chk <- data.table::data.table(
  reduction = c("pca", "harmony"),
  n_cells = c(ncol(s), ncol(s)), n_dims = c(ncol(Embeddings(s, "pca")), ncol(Embeddings(s, "harmony"))),
  n_nonfinite_cells = c(nb_pca, nb_harm),
  pct_nonfinite_cells = round(100 * c(nb_pca, nb_harm) / ncol(s), 4))
fwrite(emb_chk, file.path(OUTDIR, "P1_stageB_embedding_finiteness.csv"))
print(emb_chk)

## ---------------------------------------------------------------- 落盘（kBET 采样点）
ck <- file.path(OUTDIR, "M2b_reduced_harmony.rds")
saveRDS(s, ck)
lg("checkpoint 已保存: ", ck, " (", round(file.size(ck) / 1e6, 1), " MB)")

## ---------------------------------------------------------------- 聚类（cLISI 需要）
lg("FindNeighbors + FindClusters(0.5) ...")
s <- RunUMAP(s, reduction = "harmony", dims = 1:30, verbose = FALSE)
s <- FindNeighbors(s, reduction = "harmony", dims = 1:30, verbose = FALSE)
s <- FindClusters(s, resolution = 0.5, verbose = FALSE)
ncl <- length(unique(s$seurat_clusters))
lg("  clusters = ", ncl)

saveRDS(s, ck)
lg("已更新: ", ck, " (", round(file.size(ck) / 1e6, 1), " MB)")

## ---------------------------------------------------------------- 汇总
summ <- data.frame(
  metric = c("n_cells_total", "n_genes_total", "n_clusters", "harmony_dims"),
  value  = c(ncol(s), nrow(s), ncl, ncol(Embeddings(s, "harmony"))))
fwrite(summ, file.path(OUTDIR, "P1_stageB_summary.csv"))
fwrite(ds_tab, file.path(OUTDIR, "P1_stageB_dataset_cells.csv"))
print(summ); print(ds_tab)
lg("=== Stage B 完成 ===")
