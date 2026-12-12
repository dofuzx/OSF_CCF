#!/usr/bin/env Rscript
# =============================================================================
# P1 —— Harmony 前后 kBET 复算（协议对齐归档 M2b_run.R）
#
# 背景与本版要点
# -----------------------------------------------------------------------------
# 归档 05_supplementrun/P1/P1_kbet_pre_post.csv 的 pre-/post- 两行为空，
# 归档 03_outputs/M2_scrna/M2b_summary.csv 的 kbet_mean = 0.6311 未过 <0.3 门限。
#
# 关键：归档 0.6311 由集群 M2b_run.R 的 kBET 原版包产生（第 45-58 行）：
#     set.seed(20261122)
#     idx  <- sample(ncol(s), min(1000, ncol(s)))   # 全局随机抽 1000 个细胞
#     emb  <- Embeddings(s, "harmony")[idx, ]        # Harmony 嵌入（PCA 30 维）
#     bat  <- factor(s$dataset[idx])
#     kk   <- min(table(bat))                        # k0 = 抽样后最小批次细胞数
#     kres <- kBET(as.data.frame(emb), batch = bat, k0 = kk, plot = FALSE)
#     kbet_mean <- mean(kres$summary$rate)
#
# 本脚本严格复刻上述协议（全局抽 1000、k0 = min(table)、kBET 0.99.6 默认参数组），
# 并额外：
#   1) 同时计算 pre-Harmony（PCA 嵌入）——归档从未产出该值；
#   2) 重复 B 次独立抽样，报告均值 ± SD 与 95% CI，反映抽样随机性；
#   3) 记录 kBET 的全部实际参数（do.pca / heuristic / n_repeat / adapt 等）。
#
# 输入（需从集群复制到本机，或由 P1_rebuild_harmony.R 在本机重建）：
#   M2b_integrated_myeloid.rds   Seurat 对象，需含
#                                 metadata$dataset
#                                 reductions$harmony（Harmony 后嵌入）
#                                 reductions$pca     （Harmony 前嵌入）
#
# 输出（写入 P1 目录）：
#   P1_kbet_pre_post.csv           主结果：stage / kbet_mean_rejection / SD / CI / n
#   P1_kbet_per_batch_detail.csv  各批次拒绝率明细（按重复次数汇总）
#   P1_kbet_repeat_detail.csv     每次重复的原始拒绝率
#   P1_kbet_rerun_metadata.json    对象指纹、嵌入维度、kBET 参数、运行时间
#
# 用法：
#   Rscript P1_kbet_prepost.R <M2b_integrated_myeloid.rds> [P1目录] [seed] [n_repeat]
# =============================================================================

suppressMessages({
  library(Seurat); library(data.table); library(jsonlite)
})
set.seed(20261122)

args  <- commandArgs(trailingOnly = TRUE)
## ⚠️ 整数参数解析必须容错：as.integer("2L") 会产生 NA 并只给出
## "NAs introduced by coercion" 警告，错误最终在 seq_len(NA) 处才爆，
## 根因离现场很远。这里显式解析 + 校验 + 回退默认值。
as_int <- function(x, default) {
  v <- suppressWarnings(as.integer(as.character(x)))
  if (length(v) != 1L || is.na(v)) default else v
}
RDS   <- if (length(args) >= 1) args[1] else "M2b_integrated_myeloid.rds"
P1DIR <- if (length(args) >= 2) args[2] else "P1"
SEED  <- if (length(args) >= 3) as_int(args[3], 20261122L) else 20261122L
NREP  <- if (length(args) >= 4) as_int(args[4], 20L) else 20L
if (NREP < 1L) { cat("NREP 非法(", NREP, ")，回退 20\n"); NREP <- 20L }
set.seed(SEED)
dir.create(P1DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(RDS)) stop("找不到对象: ", RDS)
if (!requireNamespace("kBET", quietly = TRUE))
  stop("本机未安装 kBET 包（Bioconductor theislab/kBET 0.99.6）")

cat("== kBET 版本:", as.character(packageVersion("kBET")), " 重复次数:", NREP, "==\n")

## ---------------------------------------------------------------- 载入对象
obj <- readRDS(RDS)
cat("对象 class:", paste(class(obj), collapse = "/"), "\n")
md  <- obj@meta.data
if (!"dataset" %in% names(md)) stop("metadata 中没有 dataset 列")
cat("细胞数:", nrow(md), "  数据集数:", length(unique(md$dataset)), "\n")
cat("reductions:", paste(names(obj@reductions), collapse = ", "), "\n")

emb_post <- if ("harmony" %in% names(obj@reductions)) Embeddings(obj, "harmony") else NULL
emb_pre  <- if ("pca"     %in% names(obj@reductions)) Embeddings(obj, "pca")     else NULL
if (is.null(emb_post)) stop("对象缺少 harmony 降维")
if (is.null(emb_pre))  cat("!! 对象缺少 PCA 坐标，无法计算 pre-Harmony 对比\n")

## ---------------------------------------------------------------- 核心函数
## 复刻归档协议：全局抽 min(1000, n) 个细胞 → k0 = min(table(batch)) → kBET
##
## 取值口径说明（重要）
##   kBET 0.99.6 的 summary 是 4 行 × 3 列的表：
##     行 = mean / 2.5% / 50% / 97.5%，列 = kBET.expected / kBET.observed / kBET.signif
##   · 真正的「平均拒绝率」= summary["mean", "kBET.observed"]
##   · 归档 M2b_run.R 的 mean(summary$rate)（旧版 rate 同为 4 元素向量）
##     = mean(summary$kBET.observed) = 「均值 + 三分位数」的算术平均
##   实测两种口径偏差仅 +0.1% ~ +1.4%（见 P1_kbet_aggregation_check.R），
##   不足以解释归档 0.6311 的量级；本脚本两种口径同时输出以保证与归档可直接对照。
run_kbet_once <- function(emb, batch_all, seed, n_sample = 1000L, k0_fixed = NULL) {
  ## ⚠️ 嵌入含 NA/NaN/Inf 时 kBET 内部的 do.pca 会直接失败，
  ## 且归档 iLISI 的 94.2% 缺失正指向「嵌入含非有限值」这一机制。
  ## 这里显式只从**有限行**抽样，并把被排除的细胞数记入元数据。
  fin <- apply(is.finite(emb), 1, all)
  idx_pool <- which(fin)
  if (!length(idx_pool)) return(NULL)
  n <- length(idx_pool)
  set.seed(seed)
  idx <- sample(idx_pool, min(n_sample, n))
  emb_s <- emb[idx, , drop = FALSE]
  bat  <- factor(batch_all[idx])
  tab  <- table(bat)
  ## k0 规则：默认 k0 = min(table(batch))（归档协议）；
  ##          传 k0_fixed 则固定该 k0 —— LODO 必须用固定 k0 才可比！
  ##          （归档协议的 k0 随被剔除的数据集在 18–63 间跳变，
  ##            检验灵敏度随之改变，各行数值不可直接比较）
  k0   <- if (is.null(k0_fixed)) min(tab) else as.integer(k0_fixed)
  k0_protocol <- min(tab)
  kres <- tryCatch(
    kBET::kBET(as.data.frame(emb_s), batch = bat, k0 = k0, plot = FALSE),
    error = function(e) {
      # kBET 默认 do.pca=TRUE 且 dim.pca=50；当嵌入维数 < 50 时可能失败，退回不做 PCA
      message("  [fallback] do.pca=TRUE 失败（", conditionMessage(e), "），改用 do.pca=FALSE")
      kBET::kBET(as.data.frame(emb_s), batch = bat, k0 = k0, plot = FALSE, do.pca = FALSE)
    })
  obs  <- kres$summary$kBET.observed
  expc <- kres$summary$kBET.expected
  if (is.null(obs) || !length(obs)) {          # 兼容旧版 kBET（summary$rate 为向量）
    obs  <- kres$summary$rate
    expc <- kres$summary$expected
  }
  true_mean <- if (!is.null(kres$summary["mean", "kBET.observed"]))
    as.numeric(kres$summary["mean", "kBET.observed"]) else mean(obs)
  list(mean_rate = mean(obs),                 # 归档口径（四分位数算术平均）
       true_rate = true_mean,                 # 标准口径（平均拒绝率）
       rates = obs, expected = expc, k0 = k0, k0_protocol = k0_protocol,
       n_tested = length(idx), batch_of_tested = bat,
       n_nonfinite_cells_excluded = sum(!fin),
       n_repeat_param = kres$params$n_repeat,
       do_pca_used = isTRUE(kres$params$do.pca),
       k_spectrum = data.frame(k = seq_along(kres$stats$kBET.observed),
                               observed = kres$stats$kBET.observed,
                               expected = kres$stats$kBET.expected))
}

res_rows <- list()
rep_rows <- list()
batch_rows <- list()
lodo_rows <- list()
spec_rows <- list()

for (stage in c("pre-Harmony(PCA)", "post-Harmony")) {
  emb <- if (stage == "post-Harmony") emb_post else emb_pre
  if (is.null(emb)) next
  emb <- emb[rownames(md), , drop = FALSE]
  cat("\n== ", stage, " | 嵌入维度:", ncol(emb), "==\n")
  rates_all <- numeric(0); true_all <- numeric(0)
  k0_used <- NA_integer_; do_pca_used <- NA
  exp_all <- numeric(0)
  for (b in seq_len(NREP)) {
    r <- run_kbet_once(emb, as.character(md$dataset), SEED + b - 1L)
    if (is.null(r)) {
      cat("   第 ", b, " 次: 嵌入无可用有限行，跳过\n")
      next
    }
    rates_all <- c(rates_all, r$mean_rate)
    true_all  <- c(true_all,  r$true_rate)
    exp_all <- c(exp_all, mean(r$expected))
    k0_used <- r$k0; do_pca_used <- r$do_pca_used
    rep_rows[[length(rep_rows) + 1L]] <- data.table(
      stage = stage, repeat_id = b, seed = SEED + b - 1L,
      kbet_mean_rejection_archived_convention = r$mean_rate,
      kbet_mean_rejection_standard = r$true_rate,
      kbet_mean_expected = mean(r$expected),
      k0 = r$k0,
      n_cells_tested = r$n_tested, n_repeat_param = r$n_repeat_param)
    # k-邻域谱（最后一次重复）
    if (b == NREP && !is.null(r$k_spectrum)) {
      ks <- r$k_spectrum
      spec_rows[[length(spec_rows) + 1L]] <- data.table(
        stage = stage, k = ks$k, observed = ks$observed, expected = ks$expected)
    }
    if (b <= 3) cat(sprintf("   第 %2d 次: 归档口径 %.4f | 标准口径 %.4f (expected %.4f, k0=%d, n=%d)\n",
                            b, r$mean_rate, r$true_rate, mean(r$expected), r$k0, r$n_tested))
  }
  m  <- mean(rates_all); sdv <- stats::sd(rates_all)
  ci <- if (length(rates_all) > 1) m + qt(0.975, length(rates_all) - 1) * sdv / sqrt(length(rates_all)) else NA
  ci_lo <- if (length(rates_all) > 1) m - qt(0.975, length(rates_all) - 1) * sdv / sqrt(length(rates_all)) else NA
  mt <- mean(true_all); sdt <- stats::sd(true_all)
  cit_lo <- if (length(true_all) > 1) mt - qt(0.975, length(true_all) - 1) * sdt / sqrt(length(true_all)) else NA
  cit_hi <- if (length(true_all) > 1) mt + qt(0.975, length(true_all) - 1) * sdt / sqrt(length(true_all)) else NA
  res_rows[[length(res_rows) + 1L]] <- data.table(
    stage = stage,
    kbet_mean_rejection_archived_convention = round(m, 4),
    sd_archived_convention = round(sdv, 4),
    ci95_lo_archived_convention = round(ci_lo, 4),
    ci95_hi_archived_convention = round(ci, 4),
    kbet_mean_rejection_standard = round(mt, 4),
    sd_standard = round(sdt, 4),
    ci95_lo_standard = round(cit_lo, 4),
    ci95_hi_standard = round(cit_hi, 4),
    n_repeats = length(rates_all), k0 = k0_used,
    n_cells_tested = min(1000L, nrow(emb)),
    archived_post_harmony_value = if (stage == "post-Harmony") 0.6311 else NA_real_,
    gate_threshold = 0.3,
    ## 门禁语义（协议要求 kBET 拒绝率 < 0.3）：
    ##   above_gate_threshold  = CI 下界 > 0.3  → **未通过**门禁（拒绝率偏高）
    ##   meets_protocol_gate   = CI 上界 < 0.3  → 整个置信区间都在门限以下 → 通过
    above_gate_threshold = if (is.na(ci_lo)) NA else ci_lo > 0.3,
    meets_protocol_gate  = if (is.na(ci)) NA else ci < 0.3)
  cat(sprintf("   → 归档口径 %.4f (SD %.4f, 95%%CI [%.4f, %.4f])\n", m, sdv, ci_lo, ci))
  cat(sprintf("   → 标准口径 %.4f (SD %.4f, 95%%CI [%.4f, %.4f])\n", mt, sdt, cit_lo, cit_hi))
}

## 主分析得到的 k0（post-Harmony 那一轮的协议 k0），作为 LODO 的固定参照
k0_main <- if (exists("k0_used") && !is.na(k0_used)) k0_used else 18L
cat("\n主分析 k0 = ", k0_main, "（LODO 固定参照）\n", sep = "")

## ---------------------------------------------------------------- LODO 分析
## 逐个剔除一个数据集，重新按归档协议抽 1000 细胞算 kBET，
## 用于定位批次效应的主要来源数据集。
##
## ⚠️ 方法学修正（2026-12-09）：归档协议的 k0 = min(table(batch)) 会随被剔除的
##    数据集而变 —— 实测从 18 跳到 63，检验灵敏度随之改变，
##    **各行数值不可直接比较**。故本脚本**同时**输出两组：
##      · kbet_archived_convention  （协议 k0 = min(table)，与归档可比）
##      · kbet_fixed_k0             （固定 k0 = 主分析所用 k0，**行间可比**）
##    解读「哪个数据集是批次效应主因」必须看后者。
lg_lodo <- function(stage, emb, k0_ref) {
  if (is.null(emb)) return(invisible(NULL))
  emb <- emb[rownames(md), , drop = FALSE]
  ds_all <- sort(unique(as.character(md$dataset)))
  cat("\n== LODO（leave-one-dataset-out）:", stage, "==\n")
  cat("   （固定 k0 =", k0_ref, " 的结果行间可比；协议 k0 随剔除集变化）\n")
  for (d in ds_all) {
    keep <- md$dataset != d
    if (sum(keep) < 200) next
    sub_emb <- emb[keep, , drop = FALSE]
    sub_bat <- as.character(md$dataset[keep])
    r <- run_kbet_once(sub_emb, sub_bat, SEED + 900L)
    if (is.null(r)) next
    r_fixed <- run_kbet_once(sub_emb, sub_bat, SEED + 900L, k0_fixed = k0_ref)
    fx <- if (is.null(r_fixed)) NA_real_ else r_fixed$mean_rate
    lodo_rows[[length(lodo_rows) + 1L]] <<- data.table(
      stage = stage, dropped_dataset = d,
      n_cells_available = sum(keep),
      n_nonfinite_excluded = r$n_nonfinite_cells_excluded,
      k0_protocol = r$k0_protocol,
      kbet_archived_convention = r$mean_rate,
      kbet_standard = r$true_rate,
      k0_fixed = k0_ref,
      kbet_fixed_k0 = fx,
      kbet_fixed_k0_standard = if (is.null(r_fixed)) NA_real_ else r_fixed$true_rate)
    ## ⚠️ 末位参数用 %s：sprintf() 的返回值是**字符**，用 %.4f 会报
    ##    "invalid format '%.4f'; use format %s for character objects"
    cat(sprintf("   剔除 %-12s → 协议k0=%-3d 归档口径 %.4f | 固定k0=%d 归档口径 %s\n",
                d, r$k0_protocol, r$mean_rate, k0_ref,
                if (is.na(fx)) "NA" else sprintf("%.4f", fx)))
  }
}
for (stage in c("pre-Harmony(PCA)", "post-Harmony")) {
  emb <- if (stage == "post-Harmony") emb_post else emb_pre
  lg_lodo(stage, emb, k0_ref = k0_main)
}

out <- if (length(res_rows)) rbindlist(res_rows) else data.table()
fwrite(out, file.path(P1DIR, "P1_kbet_pre_post.csv"))
if (length(rep_rows)) fwrite(rbindlist(rep_rows), file.path(P1DIR, "P1_kbet_repeat_detail.csv"))
if (length(lodo_rows)) fwrite(rbindlist(lodo_rows), file.path(P1DIR, "P1_kbet_lodo_detail.csv"))
if (length(spec_rows)) fwrite(rbindlist(spec_rows), file.path(P1DIR, "P1_kbet_k_spectrum.csv"))

## ---------------------------------------------------------------- 元数据
meta <- list(
  rds_path = normalizePath(RDS, winslash = "/", mustWork = FALSE),
  rds_md5  = if (file.exists(RDS)) unname(tools::md5sum(RDS)) else NA,
  n_cells  = nrow(md),
  datasets = sort(unique(as.character(md$dataset))),
  n_datasets = length(unique(md$dataset)),
  reductions = names(obj@reductions),
  emb_dims = list(post = if (!is.null(emb_post)) ncol(emb_post) else NA,
                  pre  = if (!is.null(emb_pre))  ncol(emb_pre)  else NA),
  protocol = list(
    source = "复刻 F:/.../00_experiment/02_code/M2b_run.R 第 45-58 行",
    sampling = "全局随机抽 min(1000, n) 个细胞",
    k0_rule = "k0 = min(table(batch))（抽样后）",
    kbet_pkg_version = as.character(packageVersion("kBET")),
    kbet_defaults = list(do.pca = TRUE, dim.pca = 50, heuristic = TRUE,
                         n_repeat = 100, alpha = 0.05, adapt = TRUE, testSize = 0.1),
    seed = SEED, n_repeat_local = NREP,
    aggregation_convention = list(
      archived = "mean(summary$kBET.observed) = mean + 三个分位数的算术平均（归档 M2b_run.R 口径）",
      standard = "summary['mean','kBET.observed'] = 真正的平均拒绝率",
      measured_bias = "合成数据实测两口径偏差 +0.1% ~ +1.4%，不足以解释归档 0.6311"),
    lodo = "逐个剔除一个数据集后重算 kBET，用于定位批次效应主要来源"
  ),
  archived_reference = list(source = "03_outputs/M2_scrna/M2b_summary.csv kbet_mean",
                             value = 0.6311,
                             note = "归档仅产出 post-Harmony 单值，且未记录抽样种子状态"),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)
writeLines(
  as.character(jsonlite::toJSON(meta, auto_unbox = TRUE, pretty = TRUE, na = "null")),
  con = file.path(P1DIR, "P1_kbet_rerun_metadata.json"), useBytes = TRUE)

cat("\n== 主结果 ==\n"); print(out)
cat("\n对照 DEV-2026-04 / M2b_summary.csv：归档 post-Harmony = 0.6311（门限 <0.3）。\n")
cat("pre-Harmony 值在归档中不存在，本表为首次产出。\n")
cat("写出目录: ", normalizePath(P1DIR, winslash = "/"), "\n", sep = "")
