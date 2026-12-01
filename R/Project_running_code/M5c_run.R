# M5c_run.R — 轻量配体–受体共表达分析（CellChatDB pairs）
# FOLR2+ TAM ↔ T细胞/成纤维细胞；数据=GSE178341 h5（370k细胞）+ M2b整合髓系对象
# 偏离D6：CellChat 2.x未安装（Python依赖），改用CellChatDB配对+组均值共表达打分+置换检验
suppressMessages({library(Seurat); library(data.table); library(Matrix)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M5_mechanism")
wdir   <- "/workspace/M5_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE); dir.create(wdir, recursive = TRUE, showWarnings = FALSE)
h5f <- file.path(base, "01_data/scrna/GSE178341_crc10x_full_c295v4_submit.h5")

## ---------- 1. C1 FOLR2+ TAM细胞（GSE178341，重算strict判定） ----------
## 注：整合对象的saveRDS发生在C1赋值之前，meta无FOLR2TAM_strict列 → 在此重算（与M2b_run.R同判据）
ck_bc <- file.path(wdir, "M5c_barcodes.rds")
if (file.exists(ck_bc)) {
  bcs <- readRDS(ck_bc); cat("checkpoint: barcodes loaded\n")
} else {
  obj <- readRDS("/workspace/M2_objects/M2b_integrated_myeloid.rds")
  md <- obj@meta.data
  d178 <- md[md$dataset == "GSE178341", ]
  cat("GSE178341 myeloid cells:", nrow(d178), "\n")
  ## ID映射：整合ID = GSE178341_<h5 barcode>；h5 barcode = <sample>_id-<barcode>
  id178 <- sub("^GSE178341_", "", rownames(d178))
  ## 重算C1 strict（同M2b判据）：巨噬细胞内 FOLR2>90百分位 + MRC1/VCAM1/LYVE1/PLTP≥2阳性 + S100A8/A9/FCN1<80百分位
  msub <- subset(obj, cells = rownames(d178)[d178$cell_class == "Macrophage"])
  cm <- GetAssayData(msub, assay = "RNA", layer = "data")
  folr2v <- cm["FOLR2", ]
  g_pos <- intersect(c("MRC1", "VCAM1", "LYVE1", "PLTP"), rownames(cm))
  g_low <- intersect(c("S100A8", "S100A9", "FCN1"), rownames(cm))
  pos2 <- colSums(cm[g_pos, , drop = FALSE] > 0)
  q80 <- sapply(g_low, function(gn) quantile(cm[gn, ], 0.8))
  low80 <- if (length(g_low) > 1) colMeans(t(t(cm[g_low, ]) < q80)) else
    as.numeric(cm[g_low, ] < q80)
  ## M2b锁定判据：90分位取自全部数据集合并巨噬（52,253个），非数据集内部
  mac_all <- rownames(md)[md$cell_class == "Macrophage"]
  f2_all <- FetchData(obj, "FOLR2", cells = mac_all)[, 1]
  q90_pooled <- quantile(f2_all, 0.9)
  cat("pooled FOLR2 q90:", round(q90_pooled, 4), "| within-dataset q90:", round(quantile(folr2v, 0.9), 4), "\n")
  strict <- folr2v > q90_pooled & pos2 >= 2 & low80 < 1
  cat("GSE178341 strict FOLR2+ TAM:", sum(strict), "of", ncol(msub), "macrophages\n")
  c1_cells <- colnames(msub)[strict]   # 注意：Seurat对象colnames=细胞，rownames=基因
  mac_cells <- colnames(msub)
  other_cells <- sample(setdiff(mac_cells, c1_cells), min(15000, length(setdiff(mac_cells, c1_cells))))
  to_bc <- function(x) sub("^GSE178341_", "", x)
  bcs <- list(c1 = to_bc(c1_cells), other = to_bc(other_cells))
  rm(obj, msub, cm); invisible(gc())
  saveRDS(bcs, ck_bc)
  cat("barcodes extracted: C1", length(bcs$c1), "| other-mac", length(bcs$other), "\n")
}

## ---------- 2. h5读取 + T/fib提取 ----------
ck_mat <- file.path(wdir, "M5c_expr_matrix.rds")
if (file.exists(ck_mat)) {
  mats <- readRDS(ck_mat); cat("checkpoint: expr matrix loaded\n")
} else {
  d <- Read10X_h5(h5f)
  mat <- if (is.list(d)) d$`Gene Expression` else d
  cat("h5 dims:", dim(mat)[1], "x", dim(mat)[2], "\n")
  all_bc <- unique(c(bcs$c1, bcs$other))
  hit <- sum(all_bc %in% colnames(mat))
  cat("barcodes matched in h5:", hit, "/", length(all_bc), "\n")
  if (hit < 0.5 * length(all_bc)) stop("barcode match rate < 50% — 检查ID映射")
  ## T细胞/成纤维细胞标记（在全矩阵行子集上算，省内存）
  mk <- intersect(c("CD3D", "CD3E", "TRAC", "COL1A1", "DCN", "RGS5"), rownames(mat))
  sub_mk <- mat[mk, ]
  t_flag <- (sub_mk["CD3D", ] > 0) + (sub_mk["CD3E", ] > 0) + (if ("TRAC" %in% mk) sub_mk["TRAC", ] > 0 else 0)
  fib_flag <- (if ("COL1A1" %in% mk) sub_mk["COL1A1", ] > 0 else 0) +
              (if ("DCN" %in% mk) sub_mk["DCN", ] > 0 else 0) +
              (if ("RGS5" %in% mk) sub_mk["RGS5", ] > 0 else 0)
  bc_t   <- sample(colnames(mat)[t_flag >= 2],  min(30000, sum(t_flag >= 2)))
  bc_fib <- sample(colnames(mat)[fib_flag >= 2], min(15000, sum(fib_flag >= 2)))
  cat("T cells:", sum(t_flag >= 2), "| fibroblasts:", sum(fib_flag >= 2), "\n")
  keep <- unique(c(intersect(bcs$c1, colnames(mat)), intersect(bcs$other, colnames(mat)), bc_t, bc_fib))
  sub <- mat[, keep]
  rm(mat, d, sub_mk); invisible(gc())
  so <- CreateSeuratObject(sub)
  so <- NormalizeData(so, verbose = FALSE)
  e <- GetAssayData(so, layer = "data")
  mats <- list(e = e,
               c1 = intersect(bcs$c1, keep), other = intersect(bcs$other, keep),
               t = bc_t, fib = bc_fib)
  rm(so, sub); invisible(gc())
  saveRDS(mats, ck_mat)
  cat("expression matrix checkpointed:", dim(e), "\n")
}

## ---------- 3. 组均值表达 ----------
ck_mean <- file.path(wdir, "M5c_group_means.rds")
if (file.exists(ck_mean)) {
  gm <- readRDS(ck_mean); cat("checkpoint: group means loaded\n")
} else {
  e <- mats$e
  grp <- list(FOLR2p_TAM = mats$c1, Mac_other = mats$other,
              T_cell = mats$t, Fibroblast = mats$fib)
  gm <- sapply(grp, function(g) rowMeans(e[, g, drop = FALSE]))
  saveRDS(gm, ck_mean)
  cat("group means done:", dim(gm), "\n")
}

## ---------- 4. CellChatDB LR打分 ----------
load(file.path(base, "01_data/scrna/CellChatDB.human.rda"))
db <- CellChatDB.human$interaction
cx <- CellChatDB.human$complex
rec_units <- function(r) {
  if (r %in% rownames(cx)) {
    u <- unique(unlist(strsplit(paste(cx[r, grep("^subunit", colnames(cx))]), ";")))
    u[u != "NA" & u != ""]
  } else r
}
score_pair <- function(lig, recs, src, tgt) {
  l <- if (lig %in% rownames(gm)) gm[lig, src] else 0
  r <- max(vapply(recs, function(rr) if (rr %in% rownames(gm)) gm[rr, tgt] else 0, 0))
  if (l == 0 || r == 0) 0 else sqrt(l * r)
}
res <- rbindlist(lapply(c("FOLR2p_TAM", "Mac_other"), function(src) {
  rbindlist(lapply(c("T_cell", "Fibroblast"), function(tgt) {
    rbindlist(lapply(seq_len(nrow(db)), function(i) {
      s <- score_pair(db$ligand[i], rec_units(db$receptor[i]), src, tgt)
      if (s > 0) data.frame(source = src, target = tgt, ligand = db$ligand[i],
                           receptor = db$receptor[i], pathway = db$pathway_name[i],
                           score = round(s, 4)) else NULL
    }))
  }))
}))
cat("scored pairs:", nrow(res), "\n")
res <- res[, .SD[order(-score)], by = .(source, target)]
p_out <- file.path(outdir, "M5c_LR_pairs_all.csv")
if (file.exists(p_out)) unlink(p_out)   # S3挂载不支持覆盖已存在文件
fwrite(res, p_out, row.names = FALSE)

## ---------- 5. 置换检验（标签打乱：伪源组从全部巨噬池抽取，伪靶组从T+fib池抽取） ----------
## 与观测打分同尺度（log1p数据组均值），向量化：先取每细胞表达向量，置换只抽样向量
e <- mats$e
pool_src <- c(mats$c1, mats$other)          # 巨噬池
pool_tgt <- c(mats$t, mats$fib)             # T+fib池
nperm <- 200
top <- res[, head(.SD, 30), by = .(source, target)]
top[, p_perm := NA_real_]
for (k in seq_len(nrow(top))) {
  src_pool <- if (top$source[k] == "FOLR2p_TAM") mats$c1 else mats$other
  src_comp <- if (top$source[k] == "FOLR2p_TAM") mats$other else mats$c1
  n_s <- length(src_pool)
  ru <- rec_units(top$receptor[k]); ru <- ru[ru %in% rownames(e)]
  lg <- top$ligand[k]; lg <- lg[lg %in% rownames(e)]
  if (length(lg) == 0 || length(ru) == 0) next
  ru_use <- ru[which.max(vapply(ru, function(rr) gm[rr, top$target[k]], 0))]  # 靶组均值最高的受体亚基
  v_lig <- as.numeric(e[lg, pool_src])            # 每巨噬细胞配体表达
  v_rec <- as.numeric(e[ru_use, pool_tgt])        # 每靶细胞受体表达
  obs <- top$score[k]
  perm <- vapply(seq_len(nperm), function(p) {
    i_s <- sample.int(length(pool_src), n_s)      # 伪源组：与源组同大小
    n_t <- length(if (top$target[k] == "T_cell") mats$t else mats$fib)  # 观测靶组大小
    i_t <- sample.int(length(pool_tgt), n_t)
    sqrt(mean(v_lig[i_s]) * mean(v_rec[i_t]))
  }, 0)
  top$p_perm[k] <- (sum(perm >= obs) + 1) / (nperm + 1)
}
setorder(top, source, target, p_perm, -score)
print(head(top, 30))
p_top <- file.path(outdir, "M5c_LR_pairs_top.csv")
if (file.exists(p_top)) unlink(p_top)
fwrite(top, p_top, row.names = FALSE)
write("M5c complete", file.path(outdir, ".done_m5c"))
cat("M5c complete\n")
