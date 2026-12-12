#!/usr/bin/env Rscript
# =============================================================================
# P1_collect_results.R —— 汇总 P1 全部复算结果，逐项对照归档基线
#
# 输出（写入 P1 输出目录）：
#   P1_dataset_fidelity.csv   逐数据集：归档 vs 本机重建（pre/qc/dbl/myeloid）
#   P1_kbet_pre_post.csv      （由 P1_kbet_prepost.R 产出，此处只做转述检查）
#   P1_results_summary.json   机器可读汇总
#
# 用法: Rscript P1_collect_results.R [REBUILD_DIR] [P1_OUT_DIR]
# =============================================================================
suppressMessages({library(data.table); library(jsonlite)})

args <- commandArgs(trailingOnly = TRUE)
REBUILD <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
P1OUT   <- if (length(args) >= 2) args[2] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1"

## 归档基线：F:/.../00_experiment/03_outputs/M2_scrna/M2a_qc_summary.csv
ARCH <- data.frame(
  dataset = c("GSE178341","GSE132465","GSE144735","GSE146771",
              "GSE231559","GSE245552","GSE192935"),
  a_pre   = c(370115, 63689, 27414, 43816, 133966, 190190, 18008),
  a_qc    = c(252726, 63685, 27407, 43816,  86853, 180038, 17953),
  a_dbl   = c(242423, 60892, 26238,     NA,  80835, 167013, 16896),
  a_my    = c( 35374,  6228,  2499,  12625,  13084,  25829, 16571),
  a_source= c("provided","provided","provided","provided","marker","marker","marker"),
  stringsAsFactors = FALSE)

read_sum <- function(p) {
  if (!file.exists(p)) return(NULL)
  d <- tryCatch(fread(p, data.table = FALSE), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  d
}

rows <- list()
for (ds in ARCH$dataset) {
  cand <- c(file.path(REBUILD, "objects", paste0("stats_", ds, ".csv")),
            file.path(REBUILD, "h5_dbl", paste0(ds, "_qc_summary.csv")),
            file.path(REBUILD, "h5",     paste0(ds, "_qc_summary.csv")))
  d <- NULL; src <- NA_character_
  for (p in cand) { d <- read_sum(p); if (!is.null(d)) { src <- p; break } }
  a <- ARCH[ARCH$dataset == ds, ]
  if (is.null(d)) {
    rows[[length(rows)+1L]] <- data.frame(dataset = ds, status = "MISSING",
      stringsAsFactors = FALSE)
    next
  }
  pick <- function(cols) {
    for (cc in cols) if (cc %in% names(d)) return(d[[cc]][1])
    NA_real_
  }
  r_pre <- pick(c("cells_pre_qc","n_pre"))
  r_qc  <- pick(c("cells_post_qc"))
  r_dbl <- pick(c("cells_post_dbl"))
  r_my  <- pick(c("myeloid_cells"))
  src_used <- pick(c("myeloid_source"))
  pct <- function(x, y) if (is.na(x) || is.na(y) || y == 0) NA_real_ else round(100*(x-y)/y, 3)
  rows[[length(rows)+1L]] <- data.frame(
    dataset = ds, status = "OK",
    arch_pre = a$a_pre, reb_pre = r_pre, d_pre = r_pre - a$a_pre, pct_pre = pct(r_pre, a$a_pre),
    arch_qc = a$a_qc,  reb_qc = r_qc,  d_qc = r_qc - a$a_qc,  pct_qc = pct(r_qc, a$a_qc),
    arch_dbl = a$a_dbl, reb_dbl = r_dbl, d_dbl = r_dbl - a$a_dbl, pct_dbl = pct(r_dbl, a$a_dbl),
    arch_my = a$a_my,  reb_my = r_my,  d_my = r_my - a$a_my,  pct_my = pct(r_my, a$a_my),
    arch_source = a$a_source, reb_source = src_used,
    src_file = basename(src), stringsAsFactors = FALSE)
}
fid <- rbindlist(rows, fill = TRUE)
print(fid, digits = 10)
fwrite(fid, file.path(P1OUT, "P1_dataset_fidelity.csv"))

ok <- fid[fid$status == "OK"]
tot <- list(
  arch_total_myeloid = sum(ARCH$a_my),
  reb_total_myeloid  = sum(ok$reb_my, na.rm = TRUE),
  pct_total_myeloid  = round(100 * (sum(ok$reb_my, na.rm=TRUE) - sum(ARCH$a_my)) / sum(ARCH$a_my), 3),
  n_datasets_ok = nrow(ok), n_datasets_missing = sum(fid$status == "MISSING"),
  datasets_missing = fid$dataset[fid$status == "MISSING"],
  archive_source = "F:/.../00_experiment/03_outputs/M2_scrna/M2a_qc_summary.csv",
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
cat("\n== 汇总 ==\n"); print(tot)
writeLines(as.character(toJSON(tot, auto_unbox = TRUE, pretty = TRUE, na = "null")),
           file.path(P1OUT, "P1_results_summary.json"), useBytes = TRUE)

## ---- kBET / LISI 主结果转述（若已产出）----
for (f in c("P1_kbet_pre_post.csv","P1_kbet_lodo_detail.csv","P1_lisi_pre_post.csv",
            "P1_lisi_paired_test.csv")) {
  p <- file.path(P1OUT, f)
  if (file.exists(p)) { cat("\n== ", f, " ==\n", sep=""); print(fread(p, data.table = FALSE)) }
}
