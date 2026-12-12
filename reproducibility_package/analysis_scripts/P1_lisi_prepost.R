#!/usr/bin/env Rscript
# =============================================================================
# P1 —— Harmony 前后 LISI 独立重放（配对 + 双graph_id + 置信区间）
#
# 为什么要重放（2026-12-09 诊断结论，见 output/P1_归档LISI_kBET诊断_20261209.md）
# -----------------------------------------------------------------------------
# 归档 05_supplementrun/P1/P1_lisi_per_cell_subsample.csv：
#   ilisi_pre  仅 175/3000 有值（缺失 94.2%）
#   ilisi_post 仅 1360/3000 有值（缺失 54.7%）
#   clisi_pre / clisi_post  3000/3000 完整
# 且归档 P1_lisi_pre_post.csv 里 iLISI 的 median/mean 为空（脚本 median()/mean()
# 未加 na.rm=TRUE），q25/q75 则是从那批残缺观测值算出来的 —— 已逐位复现。
# 归档 README 把 q25 当成"中位"报告（1.23 / 1.98），并把 cLISI 的 q25 二次挪用
# 为 iLISI 的 q25（1.17），**该数字无法由归档产物支撑**。
#
# 本脚本按「独立重放 + 置信区间」的定位重新计算，并刻意补上三件归档没有的东西：
#   1) 双graph_id建图：
#      A = 在 3000 细胞子采样内部建 kNN 图（子采样自身的邻域结构）
#      B = 在全量对象上建 kNN 图，再对 3000 个被抽中的细胞取值
#      两者在统计上不等价：graph_id A 的邻域被抽样边界截断，graph_id B 更接近
#      lisi 包 RunLISI 在全对象上的行为。
#   2) 重复子采样 B 次，给出中位数/均值的抽样分布与 95% CI
#      （归档只有单次抽样，无法区分"方法学差异"与"抽样噪声"）。
#   3) 配对检验：pre/post 用**同一批细胞**，用 Wilcoxon signed-rank 检验
#      中位数提升，并给出 bootstrap CI。
#   4) 嵌入坐标有限性检查 + **非有限值容错**（见下）
#
# 【关键工程修复 v2】嵌入含 NA/NaN/Inf 时的 kNN 建图
# -----------------------------------------------------------------------------
# 单例冒烟实测：RANN::nn2() 遇到含 NaN/Inf 的坐标会直接报
#   "Cannot find more nearest neighbours than there are points"
#   （missing value where TRUE/FALSE needed）—— 整张图建不出来。
# 这与归档 iLISI 大面积缺失（pre 94.2% / post 54.7%）指向**同一机制**：
#   嵌入含非有限值 → kNN 检索到非法邻居 → LISI 传播为 NA。
# 归档 cLISI 3000/3000 完整，说明 cLISI 走的是**另一条数据通路**
# （标签向量 / SNN 图），而非同一套嵌入 kNN。
#
# 本脚本的处理（不做静默丢弃、不静默填补）：
#   · 显式统计 pre/post 嵌入的非有限细胞数（写入 P1_lisi_embedding_finiteness.csv）；
#   · kNN 图**只在有限细胞上**建立，标签同步取有限子集 → 保证下标空间对齐；
#   · 非有限细胞的 LISI 记为 NA（保留缺失语义，可与归档逐行对照）；
#   · 统计量（median/mean）用 na.rm 口径，样本数 n_finite 一并记录。
#
# LISI 定义（Lun et al., Genome Biology 2016）：
#   对每个细胞取 k 近邻，统计邻域内各批次的比例 p_b，LISI = 1 / Σ_b p_b²
#   iLISI 以 dataset 为批次变量；cLISI 以 seurat_clusters 为批次变量。
#
# 输入：M2b_reduced_harmony.rds
#       （需含 metadata$dataset、metadata$seurat_clusters、
#         reductions$pca、reductions$harmony）
#
# 输出（P1 目录）：
#   P1_lisi_pre_post.csv               主结果：4 行同构表（median/q25/q75/mean）+ CI
#   P1_lisi_per_cell_subsample.csv     归档同构的逐细胞宽表（可直接逐行比对）
#   P1_lisi_per_cell_subsample_graphB.csv  graph_id B 的同构宽表
#   P1_lisi_replay_detail.csv          每次重复子抽样的统计量
#   P1_lisi_paired_test.csv            配对检验结果
#   P1_lisi_embedding_finiteness.csv   嵌入有限性检查
#   P1_lisi_rerun_metadata.json        参数与对象指纹
#
# 用法：Rscript P1_lisi_prepost.R <M2b_reduced_harmony.rds> [P1目录] [seed] [n_sub] [k] [n_rep]
# =============================================================================
suppressMessages({
  library(Seurat); library(RANN); library(data.table); library(jsonlite)
})

## ⚠️ 整数参数解析必须容错：as.integer("2L") 会产生 NA 并只给出
## "NAs introduced by coercion" 警告，错误最终在 seq_len(NA) 处才爆。
as_int <- function(x, default) {
  v <- suppressWarnings(as.integer(as.character(x)))
  if (length(v) != 1L || is.na(v)) default else v
}

args  <- commandArgs(trailingOnly = TRUE)
RDS   <- if (length(args) >= 1) args[1] else "M2b_reduced_harmony.rds"
P1DIR <- if (length(args) >= 2) args[2] else "P1"
SEED  <- if (length(args) >= 3) as_int(args[3], 20261122L) else 20261122L
NSUB  <- if (length(args) >= 4) as_int(args[4], 3000L) else 3000L
KNN   <- if (length(args) >= 5) as_int(args[5], 100L) else 100L
NREP  <- if (length(args) >= 6) as_int(args[6], 20L) else 20L
if (NSUB < 2L) NSUB <- 2L
if (KNN  < 1L) KNN  <- 1L
if (NREP < 1L) NREP <- 1L
dir.create(P1DIR, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(RDS)) stop("找不到对象: ", RDS)

obj <- readRDS(RDS)
md  <- obj@meta.data
cat("细胞数:", nrow(md), " 数据集数:", length(unique(md$dataset)),
    " 簇数:", length(unique(md$seurat_clusters)), "\n")
has_cluster <- "seurat_clusters" %in% names(md)
stopifnot("harmony" %in% names(obj@reductions), "pca" %in% names(obj@reductions))

emb_pre  <- Embeddings(obj, "pca")[rownames(md), , drop = FALSE]
emb_post <- Embeddings(obj, "harmony")[rownames(md), , drop = FALSE]

## ---------------------------------------------------------------- 嵌入有限性检查
fin_chk <- function(e, nm) {
  ok <- is.finite(e)
  nbad_cell <- sum(!apply(ok, 1, all))
  cat(sprintf("  %-8s dim=%dx%d  非有限值单元格=%d  涉及细胞=%d (%.4f%%)\n",
              nm, nrow(e), ncol(e), sum(!ok), nbad_cell,
              100 * nbad_cell / max(nrow(e), 1)))
  data.table(reduction = nm, n_cells = nrow(e), n_dims = ncol(e),
             n_nonfinite_cells = nbad_cell,
             n_nonfinite_values = sum(!ok),
             pct_nonfinite_cells = round(100 * nbad_cell / max(nrow(e), 1), 4))
}
cat("== 嵌入坐标有限性检查 ==\n")
fin_tab <- rbind(fin_chk(emb_pre, "pca"), fin_chk(emb_post, "harmony"))
fwrite(fin_tab, file.path(P1DIR, "P1_lisi_embedding_finiteness.csv"))
print(fin_tab)

## ---- 有限子集（kNN 只能建在有限坐标上） ----
fin_pre  <- apply(is.finite(emb_pre),  1, all)
fin_post <- apply(is.finite(emb_post), 1, all)
pos_pre  <- which(fin_pre)
pos_post <- which(fin_post)
emb_pre_f  <- emb_pre[pos_pre, ,  drop = FALSE]
emb_post_f <- emb_post[pos_post, , drop = FALSE]
## 全空间下标 → 有限子空间下标（非有限细胞为 NA）
fpos_pre  <- rep(NA_integer_, nrow(md)); fpos_pre[pos_pre]  <- seq_along(pos_pre)
fpos_post <- rep(NA_integer_, nrow(md)); fpos_post[pos_post] <- seq_along(pos_post)
cat(sprintf("  有限细胞: pca %d/%d, harmony %d/%d\n",
            length(pos_pre), nrow(md), length(pos_post), nrow(md)))

## ---------------------------------------------------------------- LISI 核心
## 给定「邻域矩阵」nn（n × k，值为邻居在 labels 中的下标）与批次水平数 L，
## 计算每个细胞的 LISI = 1 / Σ_b p_b²
lisi_from_nn <- function(nn, L) {
  p <- matrix(0, nrow = nrow(nn), ncol = L)
  for (b in seq_len(L)) p[, b] <- rowSums(nn == b)
  p <- p / ncol(nn)
  1 / rowSums(p^2)
}
## 把邻居下标转成「批次水平下标」矩阵
## 注意：labels 必须与 nn 的下标空间**对齐**。
##   graph_id B 的 nn 含全量（有限）细胞下标 → labels 用有限子集的标签；
##   graph_id A 的 nn 含**子采样内**下标 → labels 用子采样细胞的标签。
codes_of <- function(nn, labels, levs) {
  matrix(match(labels[as.vector(nn)], levs), nrow = nrow(nn), ncol = ncol(nn))
}
## graph_id B：在全量（有限）坐标上建 kNN 图
build_nn_B <- function(emb_f, k) {
  RANN::nn2(emb_f, k = k + 1L, searchtype = "standard")$nn.idx[, -1, drop = FALSE]
}

lev_ds   <- levels(factor(as.character(md$dataset)))
lev_cl   <- if (has_cluster) levels(factor(as.character(md$seurat_clusters))) else NULL
lab_ds   <- as.character(md$dataset)
lab_cl   <- if (has_cluster) as.character(md$seurat_clusters) else NULL

cat("\n== 建图（全量有限坐标）==\n")
t0 <- Sys.time()
nn_pre_B  <- build_nn_B(emb_pre_f,  KNN)
nn_post_B <- build_nn_B(emb_post_f, KNN)
cat("  graph_id B 完成，用时",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "分钟\n")

## ---------------------------------------------------------------- 主循环
stat4 <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(NA_real_, NA_real_, NA_real_, NA_real_, 0L))
  c(median = median(x), q25 = unname(quantile(x, 0.25)),
    q75 = unname(quantile(x, 0.75)), mean = mean(x), n = length(x))
}
res_rows <- list(); rep_rows <- list()

## 统一计算一个 stage 的 4 个 LISI 向量（长度 = length(idx)，不可算者 NA）
calc_stage <- function(stage, idx) {
  emb_f  <- if (stage == "post-Harmony") emb_post_f else emb_pre_f
  pos_f  <- if (stage == "post-Harmony") pos_post  else pos_pre
  fpos_f <- if (stage == "post-Harmony") fpos_post else fpos_pre
  nn_B   <- if (stage == "post-Harmony") nn_post_B else nn_pre_B
  n_idx  <- length(idx)

  ## graph_id B：全量建图 → 取被抽中的细胞
  validB <- !is.na(fpos_f[idx])
  iB <- rep(NA_real_, n_idx); cB <- rep(NA_real_, n_idx)
  if (any(validB)) {
    nb <- nn_B[fpos_f[idx[validB]], , drop = FALSE]
    iB[validB] <- lisi_from_nn(codes_of(nb, lab_ds[pos_f], lev_ds), length(lev_ds))
    if (has_cluster)
      cB[validB] <- lisi_from_nn(codes_of(nb, lab_cl[pos_f], lev_cl), length(lev_cl))
  }
  ## graph_id A：子采样内部建图（仅有限细胞参与）
  validA <- !is.na(fpos_f[idx])
  iA <- rep(NA_real_, n_idx); cA <- rep(NA_real_, n_idx)
  if (any(validA)) {
    cellsA <- idx[validA]
    e <- emb_f[fpos_f[cellsA], , drop = FALSE]
    nnA <- RANN::nn2(e, k = KNN + 1L, searchtype = "standard")$nn.idx[, -1, drop = FALSE]
    iA[validA] <- lisi_from_nn(codes_of(nnA, lab_ds[cellsA], lev_ds), length(lev_ds))
    if (has_cluster)
      cA[validA] <- lisi_from_nn(codes_of(nnA, lab_cl[cellsA], lev_cl), length(lev_cl))
  }
  list(iA = iA, iB = iB, cA = cA, cB = cB)
}

cell_last <- NULL; cell_ds_last <- NULL
iA_pre <- iA_post <- iB_pre <- iB_post <- NULL
cA_pre <- cA_post <- cB_pre <- cB_post <- NULL

for (rep_id in seq_len(NREP)) {
  set.seed(SEED + rep_id - 1L)
  n <- nrow(md)
  idx <- if (n <= NSUB) seq_len(n) else sort(sample(n, NSUB))
  cells <- rownames(md)[idx]

  for (stage in c("pre-Harmony(PCA)", "post-Harmony")) {
    v <- calc_stage(stage, idx)
    for (graph_id in c("A_subsample_graph", "B_full_graph")) {
      ii <- if (graph_id == "A_subsample_graph") v$iA else v$iB
      cc <- if (graph_id == "A_subsample_graph") v$cA else v$cB
      qi <- stat4(ii); qc <- stat4(cc)
      res_rows[[length(res_rows) + 1L]] <- data.table(
        metric = "iLISI(dataset)", stage = stage, graph = graph_id,
        median = round(qi[1], 6), q25 = round(qi[2], 6),
        q75 = round(qi[3], 6), mean = round(qi[4], 6), n_finite = qi[5])
      res_rows[[length(res_rows) + 1L]] <- data.table(
        metric = "cLISI(cluster)", stage = stage, graph = graph_id,
        median = round(qc[1], 6), q25 = round(qc[2], 6),
        q75 = round(qc[3], 6), mean = round(qc[4], 6), n_finite = qc[5])
    }
    rep_rows[[length(rep_rows) + 1L]] <- data.table(
      rep_id = rep_id, stage = stage,
      iLISI_A = round(median(v$iA, na.rm = TRUE), 6), iLISI_B = round(median(v$iB, na.rm = TRUE), 6),
      cLISI_A = round(median(v$cA, na.rm = TRUE), 6), cLISI_B = round(median(v$cB, na.rm = TRUE), 6),
      n_finite_iA = sum(is.finite(v$iA)), n_finite_iB = sum(is.finite(v$iB)),
      n_finite_cA = sum(is.finite(v$cA)), n_finite_cB = sum(is.finite(v$cB)),
      n_nan_iA = sum(is.na(v$iA)), n_nan_iB = sum(is.na(v$iB)))
  }
  ## 第 1 次重复保留逐细胞明细（用于归档同构宽表 + 配对检验）
  if (rep_id == 1L) {
    cell_last <- cells; cell_ds_last <- lab_ds[idx]
    vp <- calc_stage("pre-Harmony(PCA)",  idx)
    vq <- calc_stage("post-Harmony",   idx)
    iA_pre <- vp$iA; iA_post <- vq$iA; iB_pre <- vp$iB; iB_post <- vq$iB
    cA_pre <- vp$cA; cA_post <- vq$cA; cB_pre <- vp$cB; cB_post <- vq$cB
  }
  cat(sprintf("  第 %2d 次子采样完成\n", rep_id))
}

## ---------------------------------------------------------------- 主表（汇总各次重复）
out_all <- rbindlist(res_rows)
agg <- out_all[, .(n_rep = .N,
                    median_med = median(median), median_lo = quantile(median, 0.025),
                    median_hi = quantile(median, 0.975),
                    mean_med = median(mean), mean_lo = quantile(mean, 0.025),
                    mean_hi = quantile(mean, 0.975)), by = .(metric, stage, graph)]
rep_summary <- out_all[, .(median = median(median), q25 = median(q25),
                           q75 = median(q75), mean = median(mean),
                           n_finite = median(n_finite)),
                       by = .(metric, stage, graph)]
out <- merge(rep_summary, agg, by = c("metric", "stage", "graph"))
setorder(out, metric, stage, graph)

## ---------------------------------------------------------------- 归档同构宽表
wide <- data.table(
  cell_bc = cell_last, dataset = cell_ds_last,
  ilisi_pre = round(iA_pre, 14), ilisi_post = round(iA_post, 14),
  clisi_pre = round(cA_pre, 14), clisi_post = round(cA_post, 14))
fwrite(wide, file.path(P1DIR, "P1_lisi_per_cell_subsample.csv"))

wideB <- data.table(
  cell_bc = cell_last, dataset = cell_ds_last,
  ilisi_pre = round(iB_pre, 14), ilisi_post = round(iB_post, 14),
  clisi_pre = round(cB_pre, 14), clisi_post = round(cB_post, 14))
fwrite(wideB, file.path(P1DIR, "P1_lisi_per_cell_subsample_graphB.csv"))

## ---------------------------------------------------------------- 配对检验
paired <- function(pre, post, nm) {
  ok <- is.finite(pre) & is.finite(post)
  if (!any(ok)) return(data.table(metric = nm, n_paired = 0L,
    median_pre = NA_real_, median_post = NA_real_, median_diff = NA_real_,
    ci95_lo = NA_real_, ci95_hi = NA_real_, frac_increased = NA_real_,
    wilcox_p = NA_real_))
  d <- post[ok] - pre[ok]
  w <- tryCatch(wilcox.test(post[ok], pre[ok], paired = TRUE),
                error = function(e) list(statistic = NA, p.value = NA))
  set.seed(SEED)
  bs <- replicate(20000, median(sample(d, replace = TRUE)))
  data.table(metric = nm, n_paired = sum(ok),
             median_pre = round(median(pre[ok]), 6), median_post = round(median(post[ok]), 6),
             median_diff = round(median(d), 6),
             ci95_lo = round(quantile(bs, 0.025), 6), ci95_hi = round(quantile(bs, 0.975), 6),
             frac_increased = round(mean(d > 0), 4),
             wilcox_p = signif(w$p.value, 6))
}
pt <- rbind(
  paired(iA_pre, iA_post, "iLISI(dataset)/graph_idA"),
  paired(iB_pre, iB_post, "iLISI(dataset)/graph_idB"),
  paired(cA_pre, cA_post, "cLISI(cluster)/graph_idA"),
  paired(cB_pre, cB_post, "cLISI(cluster)/graph_idB"))
fwrite(pt, file.path(P1DIR, "P1_lisi_paired_test.csv"))
print(pt)

fwrite(out, file.path(P1DIR, "P1_lisi_pre_post.csv"))
fwrite(rbindlist(rep_rows), file.path(P1DIR, "P1_lisi_replay_detail.csv"))

meta <- list(
  rds_path = normalizePath(RDS, winslash = "/", mustWork = FALSE),
  rds_md5 = unname(tools::md5sum(RDS)),
  n_cells = nrow(md), n_datasets = length(lev_ds),
  n_clusters = if (has_cluster) length(lev_cl) else NA,
  subsample_n = NSUB, knn_k = KNN, n_repeat = NREP, seed = SEED,
  lisi_def = "LISI = 1 / sum_b p_b^2 (inverse Simpson); p_b = proportion of batch b among the k nearest neighbours",
  graph_A = "kNN graph built within the 3000-cell subsample",
  graph_B = "kNN graph built on the full object; values taken for the 3000 sampled cells",
  embedding_finiteness = as.list(fin_tab),
  nonfinite_handling = paste(
    "kNN 图仅建立在坐标全有限的细胞上；非有限细胞的 LISI 记为 NA（保留缺失语义）；",
    "统计量用 na.rm 口径，n_finite 一并记录。此为 v2 相对 v1 的关键修复：",
    "RANN::nn2 遇 NaN/Inf 会整图失败，归档 iLISI 的 94.2%/54.7% 缺失指向同一机制。"),
  archive_reference = list(
    source = "05_supplementrun/P1/P1_lisi_pre_post.csv",
    note = "archived iLISI median/mean empty; q25/q75 derived from biased subsets (175/3000 pre, 1360/3000 post); README mislabels q25 as median",
    iLISI_pre_q25 = 1.22895972858592, iLISI_post_q25 = 1.9774135020681,
    cLISI_pre_median = 1.56113810484005, cLISI_post_median = 1.37095432324176),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
writeLines(as.character(jsonlite::toJSON(meta, auto_unbox = TRUE, pretty = TRUE, na = "null")),
           file.path(P1DIR, "P1_lisi_rerun_metadata.json"), useBytes = TRUE)

cat("\n== 主结果（各重复的中位代表值 + 95% CI）==\n"); print(out)
cat("\n== 配对检验 ==\n"); print(pt)
cat("\n写出目录: ", normalizePath(P1DIR, winslash = "/"), "\n", sep = "")
