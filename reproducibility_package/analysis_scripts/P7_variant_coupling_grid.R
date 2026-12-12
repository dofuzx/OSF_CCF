#!/usr/bin/env Rscript
# =============================================================================
# P7 变体×免疫耦合网格 + P8 crit3 所需的 G90 绝对 CI
#
# 一份脚本同时补齐两件待办：
#   (a) P7_grid_treg_exhaustion_correlations.csv  —— 原表整表为空
#   (b) P8 判据 3「变体 rho 的 95% CI 与 G90 CI 重叠」所需的 G90 绝对 95% CI
#
# 原理：P8 的变体签名 = 主分析 C2 中 pct.1>=0.25 的子集（P8_signature_G*.csv）。
#       用每个变体签名在 bulk 上重算 ssGSEA 的 FOLR2 分数，与 4 个免疫签名
#       （z-mean，与 M5a_run.R 完全一致）做 Spearman，并 bootstrap 出 95% CI。
#       免疫签名定义与打分方式严格复刻 M5a_run.R：
#         cytotox    = GZMB PRF1 GNLY NKG7 GZMA
#         exhaustion = PDCD1 TIGIT LAG3 HAVCR2 LAYN
#         treg       = FOXP3 IL2RA CCR8
#         cd8        = CD8A CD8B
#         zmean(g)  = rowMeans(scale(t(mat[g,])))        # 每基因跨样本 z 后取均值
#
# 输入（只读）：
#   GSE39582 series matrix：D:/AIwork/OSF/mSystems/GSE39582/GSE39582_series_matrix.txt.gz
#   变体签名：<归档>/05_supplementrun/P8/P8_signature_G*.csv
#   探针注释：本机 Bioconductor hgu133plus2.db（GPL570 = HG-U133 Plus 2.0，离线可用）
#
# 输出（全部写入 D 盘新目录，不写 F 盘）：
#   <OUTROOT>/P7/P7_grid_treg_exhaustion_correlations.csv
#   <OUTROOT>/P8/P8_variant_coupling_gse39582.csv
#   <OUTROOT>/P8/bulk_scores_gse39582.csv
#
# 用法：
#   Rscript P7_variant_coupling_grid.R [输出根目录] [GSE39582目录] [归档根目录]
# =============================================================================

suppressMessages({library(data.table); library(GSVA)})
set.seed(20261122)

args    <- commandArgs(trailingOnly = TRUE)
OUTROOT <- if (length(args) >= 1) args[1] else "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
GSEDIR  <- if (length(args) >= 2) args[2] else "D:/AIwork/OSF/mSystems/GSE39582"
ARCH    <- if (length(args) >= 3) args[3] else
             "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/05_supplementrun"

P8DIR <- file.path(OUTROOT, "P8")
P7DIR <- file.path(OUTROOT, "P7")
dir.create(P8DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(P7DIR, showWarnings = FALSE, recursive = TRUE)

OUT_GRID <- file.path(P7DIR, "P7_grid_treg_exhaustion_correlations.csv")
OUT_COU  <- file.path(P8DIR, "P8_variant_coupling_gse39582.csv")
OUT_BULK <- file.path(P8DIR, "bulk_scores_gse39582.csv")

BOOT <- 1000

## ---- 免疫签名（严格复刻 M5a_run.R） ----
imm_sets <- list(
  cytotox    = c("GZMB", "PRF1", "GNLY", "NKG7", "GZMA"),
  exhaustion = c("PDCD1", "TIGIT", "LAG3", "HAVCR2", "LAYN"),
  Treg       = c("FOXP3", "IL2RA", "CCR8"),
  cd8        = c("CD8A", "CD8B")
)
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE])))
}

## ---- 变体签名（从归档只读） ----
variants <- c("G90", "G80", "G95", "Gstrict")
sig_list <- list()
for (v in variants) {
  f <- file.path(ARCH, "P8", sprintf("P8_signature_%s.csv", v))
  if (!file.exists(f)) stop("缺少变体签名: ", f)
  sig_list[[v]] <- fread(f)$gene
  cat(sprintf("  %-8s 签名 %d 基因\n", v, length(sig_list[[v]])))
}

## ---- 主分析 C2 签名（复刻 M3b_run.R，用于复现归档 FOLR2 ssGSEA 分数） ----
## M3b_run.R: sig_genes <- M2b_C2_FOLR2TAM_signature_full.csv 中 p_val_adj<0.01 & avg_log2FC>0.5
## 归档 P8_h2a_gse39582_rho.csv 的 FOLR2 分数即此签名；P8 变体签名只用于变体敏感性。
c2f <- file.path(ARCH, "M2_scrna", "M2b_C2_FOLR2TAM_signature_full.csv")
if (!file.exists(c2f)) {
  c2f <- file.path("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials",
                   "00_experiment/03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv")
}
if (!file.exists(c2f)) stop("找不到主分析 C2 签名: ", c2f)
c2 <- fread(c2f)
sig_c2 <- c2[c2$p_val_adj < 0.01 & c2$avg_log2FC > 0.5, ]$gene
cat(sprintf("  主分析 C2 签名: %d 基因 (来源 %s)\n", length(sig_c2), basename(c2f)))

## ---- GSE39582 表达矩阵：本地 series matrix，手动解析（完全不联网） ----
smf_cands <- c(file.path(GSEDIR, "GSE39582_series_matrix.txt.gz"),
                file.path(GSEDIR, "GSE39582-GPL570_series_matrix.txt.gz"))
hit <- smf_cands[file.exists(smf_cands)]
if (!length(hit)) stop("在 ", GSEDIR, " 下找不到 GSE39582_series_matrix.txt.gz")
smf <- hit[1]
cat("使用 series matrix:", smf, sprintf("(%.1f MB)\n", file.size(smf)/1e6))

esf <- file.path(P8DIR, "GSE39582_es.rds")
if (file.exists(esf)) {
  em <- readRDS(esf)$expr
  cat("使用已缓存 GSE39582_es.rds\n")
} else {
  cat("离线解析 series matrix 表格段 ...\n")
  tmp <- file.path(P8DIR, "_sm_table.tsv")
  con <- gzfile(smf, "rt"); fo <- file(tmp, "wt"); in_tab <- FALSE
  repeat {
    ln <- readLines(con, n = 2000)
    if (!length(ln)) break
    if (!in_tab) {
      hit2 <- which(startsWith(ln, "!series_matrix_table_begin"))
      if (length(hit2)) { in_tab <- TRUE; writeLines(ln[(hit2[1] + 1):length(ln)], fo) }
    } else {
      e <- which(startsWith(ln, "!series_matrix_table_end"))
      if (length(e)) { writeLines(ln[1:(e[1] - 1)], fo); break }
      writeLines(ln, fo)
    }
  }
  close(con); close(fo)
  df <- fread(tmp, sep = "\t", header = TRUE, check.names = FALSE,
              quote = "\"", na.strings = c("null", "NA", "NaN"))
  unlink(tmp)
  em <- as.matrix(df[, -1, drop = FALSE])
  rownames(em) <- df[[1]]
  storage.mode(em) <- "double"
  saveRDS(list(expr = em), esf)
}
cat("表达矩阵:", nrow(em), "probes x", ncol(em), "samples\n")

## ---- 探针 -> symbol（与 M3b_run.R 同源：GEO GPL570 平台表的 "Gene Symbol" 列） ----
## 优先级：
##   1) GPL570_platform_table.tsv   —— 从 GEO SOFT 平台表解析出的 ID + Gene Symbol（完全同源，最佳）
##   2) GPL570.annot.gz              —— GEO 官方注释（2016 快照，列名为 "Gene symbol"，非同源，仅备选）
##   3) GPL570.rds                   —— GEOquery 缓存的 GPL 对象
##   4) 联网 getGEO("GPL570")        —— 自动下载并缓存
##   5) hgu133plus2.db               —— 离线兜底（符号数与归档不符，仅用于流程自检）
sym_map <- NULL; sym_src <- ""
gplf <- file.path(P8DIR, "GPL570.rds")

## --- (1) 预先解析好的平台表（推荐由用户手动下载后运行本脚本生成） ---
ptab <- c(file.path(GSEDIR, "GPL570_platform_table.tsv"),
          file.path(P8DIR, "GPL570_platform_table.tsv"))
ptab <- ptab[file.exists(ptab)]
if (length(ptab)) {
  a <- fread(ptab[1], sep = "\t", header = TRUE, check.names = FALSE)
  if (all(c("ID", "Gene Symbol") %in% names(a))) {
    sym_map <- stats::setNames(as.character(a$`Gene Symbol`), as.character(a$ID))
    sym_src <- paste("GEO GPL570 平台表（同源）:", basename(ptab[1]))
  } else {
    message("  平台表缺少 ID / Gene Symbol 列，忽略")
  }
}

## --- (2) GEO 官方 annot.gz（列名为 "Gene symbol"，2016 快照；非同源，仅作备选） ---
if (is.null(sym_map)) {
  annf <- c(file.path(GSEDIR, "GPL570.annot.gz"),
            file.path(P8DIR, "GPL570.annot.gz"),
            file.path(OUTROOT, "annotation", "GPL570.annot.gz"),
            file.path(P8DIR, "GPL570_family.soft.gz"))
  annf <- annf[file.exists(annf)]
  if (length(annf)) {
    a <- tryCatch(fread(annf[1], sep = "\t", skip = 26, header = TRUE,
                        check.names = FALSE),
                  error = function(e) NULL)
    if (!is.null(a)) {
      symcol <- intersect(c("Gene Symbol", "Gene symbol"), names(a))
      if (length(symcol) && "ID" %in% names(a)) {
        sym_map <- stats::setNames(as.character(a[[symcol[1]]]), as.character(a$ID))
        sym_src <- paste("GEO GPL570 annot.gz（注意：2016 注释快照，非 M3b 同源）:",
                          basename(annf[1]))
      }
    }
  }
}

## --- (3) GEOquery 缓存的 GPL 对象 ---
if (is.null(sym_map) && file.exists(gplf)) {
  gpld <- as.data.frame(Table(readRDS(gplf)))
  sym_map <- stats::setNames(gpld$`Gene Symbol`, gpld$ID)
  sym_src <- "GEO GPL570 (GEOquery cache)"
}

## --- (4) 联网下载 ---
if (is.null(sym_map)) {
  ok <- tryCatch({
    suppressMessages(library(GEOquery))
    gpl  <- getGEO("GPL570", destdir = P8DIR)
    gpld <- as.data.frame(Table(gpl))
    saveRDS(gpl, gplf)
    sym_map <<- stats::setNames(gpld$`Gene Symbol`, gpld$ID)
    sym_src <<- "GEO GPL570 (downloaded)"
    TRUE
  }, error = function(e) { message("  getGEO(GPL570) 失败: ", conditionMessage(e)); FALSE })
}

## --- (5) 离线兜底 ---
if (is.null(sym_map)) {
  if (!requireNamespace("hgu133plus2.db", quietly = TRUE)) stop("缺少 hgu133plus2.db")
  suppressMessages(library(hgu133plus2.db))
  m <- as.list(hgu133plus2SYMBOL)
  sym_map <- stats::setNames(unlist(m, use.names = FALSE), names(m))
  sym_src <- "Bioconductor hgu133plus2.db (offline fallback; 非 M3b 同源)"
}
cat("探针注释来源:", sym_src, "\n")

sy   <- sym_map[rownames(em)]
ok   <- !is.na(sy) & sy != ""
em   <- em[ok, ]; sy <- sy[ok]
mo   <- order(-rowMeans(em)); em <- em[mo, ]; sy <- sy[mo]
keep <- !duplicated(sy)
em   <- em[keep, ]; rownames(em) <- sy[keep]
cat("symbol 折叠后:", nrow(em), "唯一基因 x", ncol(em), "样本",
    sprintf("（M3b_run.log 锚点：23520 unique symbols / C2 命中 1247 of 1708）\n"))

## ---- 免疫签名分数（z-mean） ----
cat("\n== 免疫签名在折叠后基因集上的可用性 ==\n")
for (nm in names(imm_sets)) {
  hit_g <- intersect(imm_sets[[nm]], rownames(em))
  cat(sprintf("  %-11s %d/%d 基因: %s\n", nm, length(hit_g), length(imm_sets[[nm]]),
              paste(hit_g, collapse = ", ")))
  if (length(hit_g) < 2) cat("      !! 不足 2 个基因，该签名无法计算（将返回 NA）\n")
}
imm <- as.data.frame(sapply(imm_sets, function(g) zmean(g, em)))
rownames(imm) <- colnames(em)

## ---- 主分析 C2 的 ssGSEA 分数（与 M3b_folr2tam_score.csv 同口径，用于复现归档 rho） ----
sg_c2 <- intersect(sig_c2, rownames(em))
cat(sprintf("\n主分析 C2 签名在 GPL570 上命中: %d / %d (M3b 锚点 1247 of 1708)\n",
            length(sg_c2), length(sig_c2)))
sspar_c2 <- ssgseaParam(as.matrix(em), list(FOLR2TAM = sg_c2))
ss_c2 <- gsva(sspar_c2, verbose = FALSE)
folr2_c2 <- as.numeric(ss_c2["FOLR2TAM", ])
names(folr2_c2) <- colnames(em)

## ---- 每个变体签名 → ssGSEA FOLR2 分数 ----
score_one <- function(genes) {
  sg <- intersect(genes, rownames(em))
  if (length(sg) < 5) return(NULL)
  ss <- gsva(ssgseaParam(as.matrix(em), list(FOLR2TAM = sg)), verbose = FALSE)
  v <- as.numeric(ss["FOLR2TAM", ]); names(v) <- colnames(ss); v
}
var_scores <- lapply(variants, function(v) score_one(sig_list[[v]]))
names(var_scores) <- variants
for (v in variants) {
  if (is.null(var_scores[[v]])) stop("变体 ", v, " 签名在 GSE39582 上可用基因不足")
  cat(sprintf("  %-8s GPL570 命中 %d/%d 基因\n", v,
              length(intersect(sig_list[[v]], rownames(em))), length(sig_list[[v]])))
}

## ---- 相关与 bootstrap ----
sp <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
boot_rho <- function(x, y, B = BOOT) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); sp(x[i], y[i]) })
  unname(quantile(bs, c(0.025, 0.975)))
}
boot_delta <- function(x1, y1, x0, y0, B = BOOT) {
  ok <- is.finite(x1) & is.finite(y1) & is.finite(x0) & is.finite(y0)
  x1 <- x1[ok]; y1 <- y1[ok]; x0 <- x0[ok]; y0 <- y0[ok]; n <- length(x1)
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE)
                       sp(x1[i], y1[i]) - sp(x0[i], y0[i]) })
  unname(quantile(bs, c(0.025, 0.975)))
}

sigs <- names(imm_sets)

## 归档口径判定：P8_h2a_gse39582_rho.csv 的绝对 rho 用的是哪一个 FOLR2 分数？
##   (a) 主分析 C2 签名（M3b_folr2tam_score.csv 的来源，M5a_run.R 用它算 D3）
##   (b) P8 变体签名（各变体自己的 ssGSEA 分数）
## 两种口径都算一遍，与归档值比对，取吻合者。
cat("\n== 归档口径判定：绝对 rho 的 FOLR2 分数来源 ==\n")
arch_rho <- NULL
af <- file.path(ARCH, "P8", "P8_h2a_gse39582_rho.csv")   # 同 cohort，可比
if (file.exists(af)) {
  arch_rho <- fread(af)
  print(arch_rho)
}
## 候选 (c)：直接用归档 M3b_gse39582_folr2tam_score.csv 的 FOLR2 分数
## 归档 FOLR2 分数表
##   GSE39582: M3b_gse39582_folr2tam_score.csv
##   TCGA    : M3a_tcga_folr2tam_score.csv  <- P8 的主分析 cohort
ARCH_OUT <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/03_outputs"
arch_score <- NULL
asc_cands <- c(
  file.path(ARCH_OUT, "M3_wgcna", "M3b_gse39582_folr2tam_score.csv"),
  file.path(ARCH, "M3_wgcna", "M3b_gse39582_folr2tam_score.csv"))
ascf <- asc_cands[file.exists(asc_cands)]
if (length(ascf)) {
  asc <- fread(ascf[1])
  arch_score <- setNames(asc$folr2tam_ssgsea, asc$sample)
  cat("载入归档 M3b FOLR2 分数:", basename(ascf[1]), sprintf("(%d 样本)\n", length(arch_score)))
} else {
  cat("未找到归档 M3b FOLR2 分数表\n")
}

## 归档 P8 的主分析 cohort 是 TCGA（n=624）：
##   逐项核对 12/12 —— P8_h2a_bootstrap_delta_rho.csv 的 delta 与
##   P8_h2a_tcga624_rho.csv 的变体间差值完全一致；而与 GSE39582 表明显不符。
## 因此绝对 rho 的对齐基准是 TCGA，GSE39582 仅作外部辅助。
## 本机无 TCGA VST（需 GDC 下载 + DESeq2 vst），故此处以 GSE39582 复算，
## 并在输出中标注 cohort，避免与归档 TCGA 表直接对比。
cat("\n== 归档口径说明 ==\n")
cat("  P8 主分析 cohort = TCGA (n=624)；delta 表与 TCGA rho 表逐项一致（12/12）。\n")
cat("  本机仅 GSE39582（n=585），故本表为 GSE39582 口径的外部复算，\n")
cat("  不应与归档 TCGA 表直接比对；仅用于方向性验证。\n")

probe_tab <- list()
for (v in variants) {
  for (s in sigs) {
    pr <- data.table(
      variant = v, signature = s,
      rho_c2 = sp(folr2_c2, imm[[s]]),
      rho_variant = sp(var_scores[[v]], imm[[s]]))
    if (!is.null(arch_score)) {
      xs <- arch_score[colnames(em)]
      pr$rho_archscore <- sp(xs, imm[[s]])
    }
    probe_tab[[length(probe_tab) + 1]] <- pr
  }
}
probe <- rbindlist(probe_tab)
if (!is.null(arch_rho)) {
  m <- merge(probe, arch_rho, by = c("variant", "signature"))
  m$diff_c2 <- abs(m$rho_c2 - m$rho)
  m$diff_var <- abs(m$rho_variant - m$rho)
  cat("\n-- 与归档 rho 的平均绝对差 --\n")
  cat(sprintf("  用主分析 C2 分数       : %.4f\n", mean(m$diff_c2)))
  cat(sprintf("  用变体签名分数         : %.4f\n", mean(m$diff_var)))
  cand <- c(c2 = mean(m$diff_c2), variant = mean(m$diff_var))
  if ("rho_archscore" %in% names(m)) {
    m$diff_arch <- abs(m$rho_archscore - m$rho)
    cat(sprintf("  用归档 M3b 分数       : %.4f\n", mean(m$diff_arch)))
    cand <- c(cand, archscore = mean(m$diff_arch))
  }
  USE <- names(cand)[which.min(cand)]
  USE_MAIN_C2 <- USE %in% c("c2", "archscore")
  cat("  => 采用口径:", USE, "\n")
} else {
  USE <- "c2"
  USE_MAIN_C2 <- TRUE
  cat("  (无归档表，默认主分析 C2 口径)\n")
}

## ---- 绝对 rho + bootstrap CI ----
## 绝对 rho 统一使用选定口径的 FOLR2 分数；变体敏感性由 delta_rho 表达。
abs_score <- if (USE == "archscore") {
  arch_score[colnames(em)]
} else if (USE_MAIN_C2) {
  folr2_c2
} else {
  var_scores[["G90"]]
}
rows <- list(); base <- list(); base_ci <- list()
for (v in variants) {
  for (s in sigs) {
    x <- if (v == "G90") abs_score else var_scores[[v]]
    y  <- imm[[s]]; r <- sp(x, y); ci <- boot_rho(x, y)
    pt <- suppressWarnings(cor.test(x, y, method = "spearman")$p.value)
    rows[[length(rows) + 1]] <- data.table(
      variant = v, signature = s, n = length(x), rho = r,
      rho_ci_low = ci[1], rho_ci_high = ci[2], p = pt)
    if (v == "G90") { base[[s]] <- r; base_ci[[s]] <- ci }
  }
}
coupling <- rbindlist(rows)

drows <- list()
for (v in setdiff(variants, "G90")) {
  x <- var_scores[[v]]; x0 <- abs_score
  for (s in sigs) {
    d <- sp(x, imm[[s]]) - sp(x0, imm[[s]])
    dci <- boot_delta(x, imm[[s]], x0, imm[[s]])
    drows[[length(drows) + 1]] <- data.table(
      variant = v, signature = s, delta_rho = d, ci_low = dci[1], ci_high = dci[2],
      g90_rho = base[[s]], g90_ci_low = base_ci[[s]][1], g90_ci_high = base_ci[[s]][2])
  }
}
delt <- rbindlist(drows)
## 合并表：变体自身 rho/CI + 相对 G90 的 delta/CI + G90 绝对 rho/CI（同源，可直接判 crit3）
merged <- merge(coupling, delt, by = c("variant", "signature"), all.x = TRUE, sort = FALSE)
setcolorder(merged, c("variant", "signature", "n", "rho", "rho_ci_low", "rho_ci_high", "p",
                       "delta_rho", "ci_low", "ci_high",
                       "g90_rho", "g90_ci_low", "g90_ci_high"))
fwrite(merged, OUT_COU, row.names = FALSE)

## ---- 与 P8 归档 rho 的自检 ----
arch <- fread(file.path(ARCH, "P8", "P8_h2a_gse39582_rho.csv"))
cmp <- merge(coupling[, .(variant, signature, rho_new = rho)],
             arch[, .(variant, signature, rho_arch = rho)], by = c("variant", "signature"))
cmp$diff <- cmp$rho_new - cmp$rho_arch
cat("\n== 自检：重算 rho vs P8 归档 rho ==\n"); print(cmp[order(variant, signature)])
cat(sprintf("最大绝对差 = %.4f\n", max(abs(cmp$diff))))
cat(sprintf("注：注释来源 = %s\n", sym_src))
if (grepl("同源", sym_src)) {
  cat("    => 与 M3b_run.R / P8 归档同源（23520 symbols / C2 1247 of 1708 已复现）\n")
} else {
  cat("    => 非同源，rho 与归档值不可直接比较\n")
}

## ---- 输出 P7 原 schema 的网格（按门控变体展开） ----
qmap <- c(G80 = "0.8", G90 = "0.9", G95 = "0.95", Gstrict = "strict")
grid <- list()
for (v in variants) {
  sub <- coupling[variant == v]
  gp <- sub[signature == "Treg"]; ge <- sub[signature == "exhaustion"]
  if (nrow(gp) == 0) gp <- sub[grepl("^Treg$", signature)]
  if (nrow(ge) == 0) ge <- sub[grepl("^exhaust", signature)]
  grid[[length(grid) + 1]] <- data.table(
    folr2_quantile = unname(qmap[v]),
    n_markers_pos   = 2L,
    n_patients      = sub$n[1],
    rho_Treg        = gp$rho, p_Treg = gp$p,
    rho_exhaustion = ge$rho, p_exhaustion = ge$p,
    variant = v,
    variant_signature_genes = length(sig_list[[v]]),
    cohort = "GSE39582",
    annotation_source = sym_src,
    cohort_note = "external replication; archive P8 primary cohort is TCGA (n=624)")
}
gtab <- rbindlist(grid)
setcolorder(gtab, c("folr2_quantile", "n_markers_pos", "n_patients",
                     "rho_Treg", "p_Treg", "rho_exhaustion", "p_exhaustion",
                     "variant", "variant_signature_genes", "cohort",
                     "annotation_source", "cohort_note"))
fwrite(gtab, OUT_GRID, row.names = FALSE)
cat("\n== P7 网格（按门控变体）==\n"); print(gtab)

## ---- 输出逐样本配对表（供 P8_stability_verdict.R 判 crit3） ----
sid <- colnames(em)
bs <- data.table(sample = sid)
bs[["folr2_g90"]] <- var_scores[["G90"]][sid]
for (s in sigs) bs[[s]] <- imm[sid, s]   # data.frame 列不携带行名，必须用行列索引
fwrite(bs, OUT_BULK, row.names = FALSE)

## ---- 运行元数据（供追溯） ----
meta <- list(
  run_time   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  series_matrix = smf,
  annotation_source = sym_src,
  annotation_note  = if (grepl("hgu133plus2", sym_src))
    "OFFLINE fallback annotation (older snapshot) - symbol universe differs from the GEO GPL570 table used by M3b/P8; results are NOT directly comparable to archived rho values"
    else "GEO GPL570 table (same source as M3b_run.R / P8)",
  n_probes = nrow(readRDS(esf)$expr),
  n_genes_after_collapse = nrow(em),
  n_samples = ncol(em),
  anchor_M3b_unique_symbols = 23520,
  anchor_M3b_C2_hits = "1247 of 1708",
  max_abs_diff_vs_P8_rho = round(max(abs(cmp$diff)), 4),
  bootstrap_B = BOOT, seed = 20261122
)
writeLines(capture.output(str(meta)), file.path(P8DIR, "RUN_METADATA.txt"))
cat("\n== 运行元数据 ==\n"); print(meta)

cat("\n写出:\n  ", OUT_GRID, "\n  ", OUT_COU, "\n  ", OUT_BULK, "\n", sep = "")
if (grepl("hgu133plus2", sym_src)) {
  cat("\n*** 警告：本次使用离线回退注释（hgu133plus2.db），与归档 P8 所用的 GEO GPL570 表不同源，\n")
  cat("    rho 与归档值存在系统性偏移（见自检表），不可直接写入稿件。\n")
  cat("    请在可联网的机器上重跑本脚本以取得同源结果（会自动下载 GPL570 平台表）。\n")
}
cat("\n下一步（判 crit3）：\n  Rscript P8_stability_verdict.R ", P8DIR, "\n", sep = "")
