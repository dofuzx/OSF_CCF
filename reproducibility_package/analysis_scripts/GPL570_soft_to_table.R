#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# GPL570_soft_to_table.R
#
# 用途：把 GEO 的 GPL570 平台表（SOFT 格式）转成两列 TSV（ID + Gene Symbol），
#        供 P7_variant_coupling_grid.R 使用，从而得到与 M3b_run.R / P8 归档
#        **完全同源**的探针->基因映射。
#
# 为什么需要它
#   M3b_run.R 用的是  getGEO("GPL570")  ->  Table(gpl)$`Gene Symbol`
#   而 GEO 的两个可下载注释文件都不同源：
#     - GPL570.annot.gz   2016 快照，列名 "Gene symbol"（小写 s），折叠后 22189 symbols
#     - hgu133plus2.db    离线旧快照，折叠后 20815 symbols
#   M3b_run.log 的锚点是 23520 unique symbols / C2 命中 1247 of 1708，
#   只有 GEO 平台表本身（列名 "Gene Symbol"）能复现。
#
# 输入（二选一）
#   A) GEO 网页平台表（推荐，~77 MB 纯文本，列名 "Gene Symbol"）：
#        https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?targ=self&acc=GPL570&form=text&view=data
#      浏览器直接打开该链接即可另存为 GPL570_data.txt
#   B) SOFT family 压缩包（72 GB，不建议）：
#        https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/soft/GPL570_family.soft.gz
#
# 输出
#   GPL570_platform_table.tsv  （两列：ID, Gene Symbol）
#
# 用法
#   Rscript GPL570_soft_to_table.R <输入文件> [输出目录]
#   例：Rscript GPL570_soft_to_table.R GPL570_data.txt
# ---------------------------------------------------------------------------

args   <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("用法: Rscript GPL570_soft_to_table.R <SOFT 平台表文件> [输出目录]\n")
  quit(status = 1)
}
INFILE  <- args[1]
OUTDIR  <- if (length(args) >= 2) args[2] else "."
OUTFILE <- file.path(OUTDIR, "GPL570_platform_table.tsv")

if (!file.exists(INFILE)) {
  cat("找不到输入文件:", INFILE, "\n")
  quit(status = 1)
}
cat("读取:", INFILE, sprintf("(%.1f MB)\n", file.size(INFILE) / 1e6))

## ---- 流式解析：定位 !platform_table_begin / !platform_table_end ----
con <- file(INFILE, "r")
con <- if (grepl("\\.gz$", INFILE, ignore.case = TRUE)) gzfile(INFILE, "rt") else con

header    <- NULL
ids       <- character(0)
symbols   <- character(0)
in_table  <- FALSE
n_rows    <- 0

## 批量读取：readLines(con, n = 1) 在大文件上会因连接缓存上限而静默中断
## （实测在第 35177 行处截断），故按块读取并对每块独立处理。
sym_idx <- NA_integer_
chunk_n <- 5000
repeat {
  ln <- readLines(con, n = chunk_n, warn = FALSE)
  if (!length(ln)) break
  if (!in_table) {
    hit2 <- which(startsWith(ln, "!platform_table_begin"))
    if (!length(hit2)) next
    in_table <- TRUE
    ln <- ln[(hit2[1] + 1):length(ln)]
  }
  if (!length(ln)) next
  end2 <- which(startsWith(ln, "!platform_table_end"))
  last_chunk <- length(end2) > 0
  if (last_chunk) ln <- ln[seq_len(end2[1] - 1)]
  for (i in seq_along(ln)) {
    line <- ln[i]
    if (is.null(header)) {
      header <- strsplit(line, "\t", fixed = TRUE)[[1]]
      sym_idx <- which(header == "Gene Symbol")[1]
      if (is.na(sym_idx)) {
        cat("表头缺少 'Gene Symbol' 列。实际列名:\n",
            paste(header, collapse = " | "), "\n")
        close(con); quit(status = 1)
      }
      next
    }
    f <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(f) < length(header)) next        # 短行：跳过
    ids[n_rows + 1]     <- f[1]
    symbols[n_rows + 1] <- f[sym_idx]
    n_rows <- n_rows + 1
  }
  if (n_rows %% 10000 < chunk_n) cat("  已解析", n_rows, "行\n")
  if (last_chunk) break
}
close(con)

if (is.null(header)) {
  cat("未找到 !platform_table_begin —— 这不是平台 SOFT 表文件。\n")
  quit(status = 1)
}
if (!("Gene Symbol" %in% header)) {
  cat("表头缺少 'Gene Symbol' 列。实际列名:\n", paste(header, collapse = " | "), "\n")
  quit(status = 1)
}
if (n_rows < 50000) {
  cat("!! 警告：仅解析到", n_rows, "行（完整平台表应为 54675 行）。\n")
  cat("   输入文件可能未下载完整，请重新下载后重试。\n")
}
cat("表头列数:", length(header), "  数据行:", n_rows, "\n")
cat("Gene Symbol 列位置:", which(header == "Gene Symbol"), "\n")

## ---- 去重：同一探针 ID 只保留第一条（与平台表一一对应） ----
keep <- !duplicated(ids)
cat("去重后探针数:", sum(keep), "\n")

## ---- 写出 ----
out <- data.frame(ID = ids[keep], `Gene Symbol` = symbols[keep],
                  check.names = FALSE, stringsAsFactors = FALSE)
write.table(out, OUTFILE, sep = "\t", quote = FALSE, row.names = FALSE)
cat("已写出:", OUTFILE, sprintf("(%.1f MB)\n", file.size(OUTFILE) / 1e6))

## ---- 自检：与 M3b_run.log 锚点比对 ----
##   锚点（来自 00_experiment/04_logs/M3b_run.log）:
##     GSE39582: 54675 probes x 585 samples
##     after collapse: 23520 unique symbols
##     signature genes on GPL570: 1247 of 1708
cat("\n== 自检：探针->symbol 折叠 ==\n")
sy <- out$`Gene Symbol`
sy[is.na(sy) | sy == ""] <- NA
ok <- !is.na(sy)
n_probe_ok <- sum(ok)
n_unique   <- length(unique(sy[ok]))
cat(sprintf("  有 symbol 的探针: %d / %d\n", n_probe_ok, nrow(out)))
cat(sprintf("  折叠后唯一 symbol: %d   （M3b 锚点 23520）\n", n_unique))
if (n_unique == 23520) {
  cat("  => 与 M3b_run.R 锚点完全一致，注释同源。\n")
} else {
  cat("  => 与锚点不一致，请核对输入文件是否为 view=data 的完整平台表。\n")
}
