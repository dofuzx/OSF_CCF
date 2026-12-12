#!/usr/bin/env Rscript
# =============================================================================
# P8 稳定性判据逐项判定  (补 P8_stability_verdict.csv 的空表)
#
# 输入（均已在 P8/ 中）：
#   P8_preregistered_stability_criteria.csv   预注册判据
#   P8_h2a_tcga624_rho.csv                    TCGA  各变体 × 4 签名 ρ
#   P8_h2a_gse39582_rho.csv                   GSE39582 各变体 × 4 签名 ρ
#   P8_h2a_bootstrap_delta_rho.csv            Δρ 及 bootstrap 95% CI
#   P8_signature_stability.csv                两两签名稳定性
# 可选输入（提供后自动补判 crit3「变体 ρ 的 95% CI 与 G90 CI 重叠」）：
#   bulk_scores_tcga.csv / bulk_scores_gse39582.csv
#   列名：sample, folr2_g90, cytotox, exhaustion, treg, cd8
#   （逐样本 FOLR2(G90 变体签名 ssGSEA) 与 4 个免疫签名 z-mean）
#
# 输出：P8_stability_verdict.csv（与原表同 schema）
# 用法：Rscript P8_stability_verdict.R [P8目录]
# =============================================================================

suppressMessages({library(data.table)})
set.seed(20261122)

args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1) args[1] else "P8"
## 输入目录（只读，默认取归档中的 P8）；输出写到 OUTDIR
INP   <- if (length(args) >= 2) args[2] else
           "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/05_supplementrun/P8"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
OUT   <- file.path(OUTDIR, "P8_stability_verdict.csv")

need <- function(f) file.path(INP, f)
for (f in c("P8_preregistered_stability_criteria.csv", "P8_h2a_tcga624_rho.csv",
            "P8_h2a_gse39582_rho.csv", "P8_h2a_bootstrap_delta_rho.csv",
            "P8_signature_stability.csv")) {
  if (!file.exists(need(f))) stop("缺少输入文件: ", need(f))
}

crit  <- fread(need("P8_preregistered_stability_criteria.csv"))
tcga  <- fread(need("P8_h2a_tcga624_rho.csv"))
ext   <- fread(need("P8_h2a_gse39582_rho.csv"))
dlt   <- fread(need("P8_h2a_bootstrap_delta_rho.csv"))
stab  <- fread(need("P8_signature_stability.csv"))

BASE      <- "G90"
VARIANTS  <- c("G80", "G95", "Gstrict")
SIGS      <- unique(tcga$signature)
MAX_DRHO  <- 0.10     # 判据 2 阈值
MIN_RHO   <- 0.80     # 判据 5 阈值（两两 Spearman）
JACC_MIN  <- 0.10     # 判据 5 附加：overlap 需有实质共享（见 README 说明）

cat("== 预注册判据 ==\n"); print(crit)

## ---- crit3 的可选输入 ----
bulk <- list()
for (coh in c("tcga", "gse39582")) {
  f <- file.path(OUTDIR, sprintf("bulk_scores_%s.csv", coh))
  if (!file.exists(f)) f <- file.path(INP, sprintf("bulk_scores_%s.csv", coh))
  if (file.exists(f)) {
    b <- fread(f); bulk[[coh]] <- b
    cat(sprintf("  已载入逐样本表 %s (%d 样本)\n", basename(f), nrow(b)))
  }
}

## ---- 同源重算表（变体 CI 与 G90 CI 出自同一次计算，用于 crit3） ----
## 优先用 TCGA 口径（P8 的主分析 cohort；delta 表与 TCGA rho 表逐项一致）。
recoup <- NULL
for (cf in c(file.path(OUTDIR, "P8_tcga_variant_coupling.csv"),
             file.path(OUTDIR, "P8_variant_coupling_gse39582.csv"))) {
  if (file.exists(cf)) { recoup <- fread(cf); cat("  已载入同源耦合表:", basename(cf),
      sprintf("(%d 行)\n", nrow(recoup))); break }
}
if (is.null(recoup)) {
  for (cf in c(file.path(INP, "P8_tcga_variant_coupling.csv"),
               file.path(INP, "P8_variant_coupling_gse39582.csv"))) {
    if (file.exists(cf)) { recoup <- fread(cf); cat("  已载入同源耦合表:", basename(cf),
        sprintf("(%d 行)\n", nrow(recoup))); break }
  }
}

## ---- 可选：从逐样本表 bootstrap 出 G90 各签名的绝对 95% CI ----
abs_ci <- list()
if (length(bulk)) {
  for (coh in names(bulk)) {
    b <- bulk[[coh]]
    if (all(c("folr2_g90", SIGS) %in% names(b))) {
      ci <- matrix(NA_real_, length(SIGS), 2, dimnames = list(SIGS, c("lo", "hi")))
      for (s in SIGS) {
        x <- b$folr2_g90; y <- b[[s]]
        ok <- is.finite(x) & is.finite(y)
        x <- x[ok]; y <- y[ok]; n <- length(x)
        bs <- replicate(1000, {
          i <- sample.int(n, n, replace = TRUE)
          suppressWarnings(cor(x[i], y[i], method = "spearman"))
        })
        ci[s, ] <- unname(quantile(bs, c(0.025, 0.975), na.rm = TRUE))
      }
      abs_ci[[coh]] <- ci
      cat(sprintf("  %s: G90 绝对 95%% CI 已由逐样本表 bootstrap 得到\n", coh))
    }
  }
}

## ---- 判据判定 ----
getrho <- function(dt, v, sg) {
  r <- dt[dt$variant == v & dt$signature == sg]
  if (nrow(r) == 0) return(NA_real_)
  as.numeric(r$rho[1])
}
getp <- function(dt, v, sg) {
  r <- dt[dt$variant == v & dt$signature == sg]
  if (nrow(r) == 0) return(NA_real_)
  as.numeric(r$p[1])
}

res <- list()
for (v in VARIANTS) {
  for (s in SIGS) {
    ## crit1 符号不变（TCGA 与 GSE39582 同时满足才算 TRUE）
    r_tc <- getrho(tcga, v, s);  r_tc0 <- getrho(tcga, BASE, s)
    r_ex <- getrho(ext,  v, s);  r_ex0 <- getrho(ext,  BASE, s)
    c1 <- is.finite(r_tc) && is.finite(r_tc0) && is.finite(r_ex) && is.finite(r_ex0) &&
          sign(r_tc) == sign(r_tc0) && sign(r_ex) == sign(r_ex0)

    ## crit2 |Δρ| ≤ 0.10
    d <- dlt[variant == v & signature == s]
    dr <- if (nrow(d)) as.numeric(d$delta_rho[1]) else NA_real_
    c2 <- is.finite(dr) && abs(dr) <= MAX_DRHO

    ## crit3 变体 ρ 的 95% CI 与 G90 CI 重叠
    ## 优先用同源重算表（变体 CI 与 G90 CI 出自同一次计算；TCGA 口径优先）
    c3 <- NA
    if (!is.null(recoup)) {
      rr <- recoup[recoup$variant == v & recoup$signature == s]
      if (nrow(rr) == 1) {
        ## 同源合并表：变体自身 CI + G90 CI
        if (all(c("rho_ci_low", "rho_ci_high", "g90_ci_low", "g90_ci_high") %in% names(rr))) {
          vlo <- as.numeric(rr$rho_ci_low[1]);  vhi <- as.numeric(rr$rho_ci_high[1])
          glo <- as.numeric(rr$g90_ci_low[1]);  ghi <- as.numeric(rr$g90_ci_high[1])
          if (all(is.finite(c(vlo, vhi, glo, ghi)))) c3 <- (vlo <= ghi) && (vhi >= glo)
        } else if (all(c("rho_ci_low", "rho_ci_high") %in% names(rr))) {
          ## 纯变体表：G90 的 CI 需从 G90 行取
          g <- recoup[recoup$variant == "G90" & recoup$signature == s]
          if (nrow(g) == 1 && all(c("rho_ci_low", "rho_ci_high") %in% names(g))) {
            vlo <- as.numeric(rr$rho_ci_low[1]);  vhi <- as.numeric(rr$rho_ci_high[1])
            glo <- as.numeric(g$rho_ci_low[1]);   ghi <- as.numeric(g$rho_ci_high[1])
            if (all(is.finite(c(vlo, vhi, glo, ghi)))) c3 <- (vlo <= ghi) && (vhi >= glo)
          }
        }
      }
    }
    if (is.na(c3) && length(abs_ci)) {
      for (coh in names(abs_ci)) {
        rr <- getrho(if (coh == "tcga") tcga else ext, v, s)
        if (is.finite(rr) && is.finite(abs_ci[[coh]][s, "lo"])) {
          ov <- (rr <= abs_ci[[coh]][s, "hi"]) && (rr >= abs_ci[[coh]][s, "lo"])
          c3 <- if (is.na(c3)) ov else (c3 && ov)
        }
      }
    }

    ## crit4 GSE39582 方向与显著性一致
    p_ex <- getp(ext, v, s)
    c4 <- is.finite(r_ex) && is.finite(r_ex0) && sign(r_ex) == sign(r_ex0) &&
          is.finite(p_ex) && p_ex < 0.05

    res[[length(res) + 1]] <- data.table(
      variant = v, signature = s,
      crit1_sign_same = c1,
      crit2_abs_drho_le_0.10 = c2,
      crit3_ci_overlap = if (is.na(c3)) "NA_pending_absolute_CI" else c3,
      delta_rho = dr,
      crit4_gse39582_direction = c4
    )
  }
}

out <- rbindlist(res)

## ---- crit5 与 overall_stable（判据 5 是变体层面的，落到每个签名的行上） ----
for (v in VARIANTS) {
  st <- stab[variant1 == BASE & variant2 == v]
  if (nrow(st) == 0) st <- stab[variant1 == v & variant2 == BASE]
  c5 <- NA
  if (nrow(st)) {
    rho <- as.numeric(st$spearman_log2FC[1]); jac <- as.numeric(st$jaccard[1])
    ov  <- as.numeric(st$n_overlap[1]); ns <- as.numeric(st$n_sig2[1])
    c5 <- is.finite(rho) && rho >= MIN_RHO && jac >= JACC_MIN && ov >= 3
    cat(sprintf("  crit5 %s vs %s: rho=%.3f (>=%.2f)  Jaccard=%.3f  overlap=%d  -> %s\n",
                BASE, v, rho, MIN_RHO, jac, ov, c5))
  }
  idx <- out$variant == v
  out$crit5_signature_stability[idx] <- c5
  ## overall：可判项全 TRUE 才算 stable；crit3 缺失时记为 pending
  base_ok <- out$crit1_sign_same[idx] & out$crit2_abs_drho_le_0.10[idx] &
             out$crit4_gse39582_direction[idx]
  crit3 <- out$crit3_ci_overlap[idx]
  ov <- character(length(idx))
  for (k in seq_along(idx)) {
    c3v <- as.character(crit3[k])
    if (!isTRUE(base_ok[k]) || !isTRUE(c5)) {
      ov[k] <- "FALSE"                      # 已有可判项失败，直接判否
    } else if (grepl("^NA", c3v)) {
      ov[k] <- "pending_crit3"              # 仅缺 CI 重叠判定
    } else if (c3v %in% c("TRUE", "FALSE")) {
      ov[k] <- if (c3v == "TRUE") "TRUE" else "FALSE"
    } else {
      ov[k] <- "pending_crit3"
    }
  }
  out$overall_stable[idx] <- ov
}

setcolorder(out, c("variant", "signature", "crit1_sign_same", "crit2_abs_drho_le_0.10",
                    "crit3_ci_overlap", "delta_rho", "crit4_gse39582_direction",
                    "crit5_signature_stability", "overall_stable"))
fwrite(out, OUT, row.names = FALSE)
cat("\n== 判定结果 ==\n"); print(out)
cat("\n写出:", OUT, "\n")
if (any(grepl("^NA", as.character(out$crit3_ci_overlap)))) {
  cat("\n注意：crit3 仍为 NA。补判需要逐样本配对表\n",
      "  bulk_scores_tcga.csv / bulk_scores_gse39582.csv\n",
      "  列：sample, folr2_g90, cytotox, exhaustion, treg, cd8\n",
      "  生成方式见 P7_variant_coupling_grid.R（下载 GSE39582 后自动产出 GSE39582 侧）。\n", sep = "")
}
