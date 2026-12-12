#!/usr/bin/env Rscript
# =============================================================================
# P1 —— kBET 聚合口径核验
#
# 关键问题：归档 M2b_run.R 用 mean(kres$summary$rate) 得到 kbet_mean = 0.6311。
#           但 kBET 0.99.6 的 summary 是 4 行 × 3 列：
#             行 = mean / 2.5% / 50% / 97.5%
#             列 = kBET.expected / kBET.observed / kBET.signif
#           因此 mean(summary$kBET.observed) 等于「均值 + 三个分位数」的算术平均，
#           **不是**平均拒绝率。若分布右偏，该聚合会系统性高估真实拒绝率。
#
# 本脚本用合成数据量化该偏差，并给出正确的取值方式。
# =============================================================================
suppressMessages({ library(Seurat); library(kBET) })

set.seed(20261122)
NS <- 500L           # 每批细胞数
NB <- 4L             # 批次数
NG <- 50L            # 嵌入维度
NREP_INTERNAL <- 20 # kBET 内部蒙特卡洛重复（默认 100，核验时降低以节省时间）

mk <- function(shift, seed) {
  set.seed(seed)
  embs <- lapply(seq_len(NB), function(b) {
    m <- matrix(rnorm(NS * NG, mean = shift[b], sd = 1), nrow = NS, ncol = NG)
    m
  })
  e <- do.call(rbind, embs)
  list(emb = e, batch = factor(rep(paste0("B", seq_len(NB)), each = NS)))
}

cat("=== kBET 版本:", as.character(packageVersion("kBET")), "===\n\n")

for (shift_set in list(c(0, 0, 0, 0), c(0, 2, 4, 6))) {
  d <- mk(shift_set, 1)
  k0 <- min(table(d$batch))
  kres <- kBET(as.data.frame(d$emb), batch = d$batch, k0 = k0, plot = FALSE,
               n_repeat = NREP_INTERNAL)

  cat("---- 批次偏移:", paste(shift_set, collapse = ","), "----\n")
  cat("summary 表（kBET.observed 列）:\n")
  print(kres$summary[, c("kBET.expected", "kBET.observed", "kBET.signif")])

  obs_vec <- kres$summary$kBET.observed
  cat(sprintf("\n  summary['mean','kBET.observed']  = %.4f   <- 真正的平均拒绝率\n",
              kres$summary["mean", "kBET.observed"]))
  cat(sprintf("  mean(summary$kBET.observed)     = %.4f   <- 归档 M2b_run.R 的口径\n",
              mean(obs_vec)))
  cat(sprintf("  聚合偏差 (mean(四分位) - 真值)    = %+.4f\n",
              mean(obs_vec) - kres$summary["mean", "kBET.observed"]))
  cat(sprintf("  相对高估                       = %+.1f%%\n\n",
              100 * (mean(obs_vec) - kres$summary["mean", "kBET.observed"]) /
              kres$summary["mean", "kBET.observed"]))
}

cat("=== 结论 ===\n")
cat("归档 0.6311 若来自 mean(summary$rate)（旧版 rate 同为 4 元素向量），\n")
cat("则它是「均值+3 分位数」的算术平均，而非平均拒绝率。\n")
cat("正确取值应为 summary['mean','kBET.observed']。\n")
