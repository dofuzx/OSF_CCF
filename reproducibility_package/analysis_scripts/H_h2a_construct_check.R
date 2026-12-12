# -*- coding: utf-8 -*-
## H: H2a 构念分离检验（审稿意见第 3 条：共享 marker / 组成混杂）
##
## 三层证据，口径逐层写清：
##  L0 归档口径复现 —— 用归档 M3a/M3b 的 full-C2 ssGSEA 分数 + 本地矩阵 zmean 免疫签名，
##     复现归档 M5a_D3_folr2_vs_signatures.csv 的 rho（TCGA .729/.752/.391/.457；
##     GSE39582 .492/.250/.136/.116）。这是文稿引用的那一层。
##  L1 组成校正 —— 秩偏相关，控制 CD8 含量（CD8A/CD8B z 均值，不在 C2 内）与
##     髓系含量代理（M1_mac + Monocyte 的 9 个标记，与 C2 零共享）。
##  L2 marker-disjoint 重打分 —— C2 剔除全部免疫/去卷积标记、免疫集合剔除 C2 成员后重打分。
##
## 关键修正（相对 V8 首版 H）：
##  - C2 读取改为 row.names=NULL + check.names=FALSE，用 gene / p_val_adj / avg_log2FC 三列
##  - bootstrap 改为有放回抽样 sample.int(n, n, replace=TRUE)
##    （旧写法 replace=FALSE 只做置换，秩偏相关对联合置换不变 -> CI 退化为点值）
##  - 髓系组成代理改用与 C2 零共享的标记（M1_mac + Monocyte）；
##    旧写法用 M2_mac（含 4 个 C2 共享标记）会同时扣除评分自身的一部分
##  - GSVA 2.x：minSize 传给 ssgseaParam 而非 gsva()
##
## 输入：F: 归档（只读）  输出：D:/AIwork/OSF/mSystems/V8_supplement_20261210/results
setwd("D:/AIwork/OSF/mSystems/V8_supplement_20261210")
RES <- "results"; dir.create(RES, showWarnings = FALSE, recursive = TRUE)
P8  <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P8"
ARCH <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/03_outputs"
CACHE <- file.path(P8, "_tcga_cache")

set.seed(20261122); BOOT <- 1000

## ---------- helpers ----------
sp <- function(x, y) { ok <- is.finite(x) & is.finite(y); if (sum(ok) < 10) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman")) }
pval_sp <- function(x, y) { ok <- is.finite(x) & is.finite(y); if (sum(ok) < 10) return(NA_real_)
  suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value) }
pS <- function(x, y, z) {          # rank-partial Spearman, controlling for z
  ok <- is.finite(x) & is.finite(y) & is.finite(z); if (sum(ok) < 10) return(NA_real_)
  x <- x[ok]; y <- y[ok]; z <- z[ok]
  r <- rank(x); s <- rank(y); t <- rank(z)
  suppressWarnings(cor(residuals(lm(r ~ t)), residuals(lm(s ~ t)), method = "pearson")) }
pS2 <- function(x, y, z1, z2) {    # controlling for two covariates
  ok <- is.finite(x) & is.finite(y) & is.finite(z1) & is.finite(z2)
  if (sum(ok) < 10) return(NA_real_)
  x <- x[ok]; y <- y[ok]; z1 <- z1[ok]; z2 <- z2[ok]
  r <- rank(x); s <- rank(y)
  suppressWarnings(cor(residuals(lm(r ~ z1 + z2)), residuals(lm(s ~ z1 + z2)), method = "pearson")) }
boot_pS <- function(x, y, z, B = BOOT) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  x <- x[ok]; y <- y[ok]; z <- z[ok]; n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  out <- replicate(B, { i <- sample.int(n, n, replace = TRUE); pS(x[i], y[i], z[i]) })
  unname(quantile(out, c(0.025, 0.975))) }
boot_pS2 <- function(x, y, z1, z2, B = BOOT) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z1) & is.finite(z2)
  x <- x[ok]; y <- y[ok]; z1 <- z1[ok]; z2 <- z2[ok]; n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  out <- replicate(B, { i <- sample.int(n, n, replace = TRUE); pS2(x[i], y[i], z1[i], z2[i]) })
  unname(quantile(out, c(0.025, 0.975))) }
fmt_ci <- function(ci) if (any(is.na(ci))) "不可估计" else sprintf("%.3f to %.3f", ci[1], ci[2])
bh <- function(p) { p <- as.numeric(p); ok <- is.finite(p); q <- rep(NA_real_, length(p))
  if (any(ok)) { po <- p[ok]; o <- order(po); n <- length(po)
    qo <- pmin(1, rev(cummin(rev(po * n / seq_len(n)))))
    q[ok][o] <- qo }
  q }

## ---------- 签名定义（与 M5a_run.R 第 17-21 行同口径） ----------
sets <- list(cytotox = c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion = c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             treg = c("FOXP3","IL2RA","CCR8"),
             cd8 = c("CD8A","CD8B"))
deconv <- list(CD8_Tcell = c("CD8A","CD8B","GZMK","GZMA"),
               Treg = c("FOXP3","IL2RA","CTLA4","IKZF2"),
               NK_cell = c("NCAM1","NCR1","KLRD1","KLRF1"),
               B_cell = c("MS4A1","CD79A","CD79B","BANK1"),
               M1_mac = c("IL1B","NLRP3","CXCL9","CXCL10","IDO1"),
               M2_mac = c("MRC1","CD163","MSR1","CD5L"),
               Monocyte = c("S100A8","S100A9","LYZ","VCAN"),
               DC = c("CLEC9A","CD1C","FCER1A","BATF3"),
               Neutrophil = c("CEACAM8","CSF3R","FPR1","S100A12"))
myeloid_proxy_genes <- unique(c(deconv$M1_mac, deconv$Monocyte))

## ---------- C2 签名（正确读取） ----------
c2_tab <- read.csv(file.path(ARCH, "M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"),
                    row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("gene","p_val_adj","avg_log2FC") %in% names(c2_tab)))
c2 <- unique(as.character(c2_tab$gene[c2_tab$p_val_adj < 0.01 & c2_tab$avg_log2FC > 0.5]))
all_mark <- unique(c(unlist(sets, use.names = FALSE), unlist(deconv, use.names = FALSE)))
c2_dis   <- setdiff(c2, all_mark)
cat("C2 signature genes:", length(c2), " -> marker-disjoint:", length(c2_dis),
    "(removed:", paste(setdiff(c2, c2_dis), collapse = ","), ")\n")
cat("myeloid proxy markers:", length(myeloid_proxy_genes),
    "| C2 overlap:", length(intersect(myeloid_proxy_genes, c2)), "\n")

## ---------- 通用 ----------
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE]))) }
ssgsea_score <- function(genes, mat) {
  sg <- intersect(genes, rownames(mat)); if (length(sg) < 5) return(rep(NA_real_, ncol(mat)))
  p <- ssgseaParam(as.matrix(mat), list(S = sg), minSize = 1)
  v <- as.numeric(gsva(p, verbose = FALSE)[1, ]); names(v) <- colnames(mat); v }

## ================================================================
## 表达矩阵
## ================================================================
suppressMessages(library(GSVA))

## TCGA VST（23253 x 624，来自 P8 缓存，与归档 M5a 同一份 /workspace/M3_objects/tcga_vst.rds）
vst <- as.matrix(readRDS(file.path(CACHE, "tcga_vst.rds")))
cat("TCGA VST:", nrow(vst), "x", ncol(vst), "\n")

## GSE39582 归档表达对象（探针级 -> GPL570 注释 -> 基因级）
es <- readRDS(file.path(P8, "GSE39582_es.rds"))
em <- as.matrix(es$expr)
cat("archived es object:", nrow(em), "probes x", ncol(em), "samples\n")
plat <- read.delim("D:/AIwork/OSF/mSystems/GSE39582/GPL570_platform_table.tsv",
                   check.names = FALSE, stringsAsFactors = FALSE)
sy_col <- intersect(c("Gene Symbol","Symbol","gene_symbol"), names(plat))[1]
sy <- plat[[sy_col]]; names(sy) <- plat[[1]]; sy[is.na(sy)] <- ""
keep <- sy[rownames(em)]; ok <- !is.na(keep) & keep != ""
em <- em[ok, , drop = FALSE]; keep <- keep[ok]
mo <- order(-rowMeans(em)); em <- em[mo, , drop = FALSE]; keep <- keep[mo]
em <- em[!duplicated(keep), , drop = FALSE]; rownames(em) <- keep[!duplicated(keep)]
cat("gene-level:", nrow(em), "x", ncol(em), "\n")

## 归档 FOLR2 分数（full C2 ssGSEA，文稿引用口径）
f2_tcga <- read.csv(file.path(ARCH, "M3_wgcna/M3a_tcga_folr2tam_score.csv"))
names(f2_tcga)[1] <- "sample"; names(f2_tcga)[2] <- "folr2"
f2_gse  <- read.csv(file.path(ARCH, "M3_wgcna/M3b_gse39582_folr2tam_score.csv"))

## ================================================================
## 主流程
## ================================================================
run_all <- function(cohort, mat, f2_vec, sample_ids, expr_label) {
  cat("\n===================== ", cohort, " =====================\n")
  n <- length(sample_ids)
  f2 <- f2_vec; names(f2) <- sample_ids

  ## 免疫签名（zmean，与 M5a_run.R 同口径）+ 髓系含量代理
  imm <- sapply(sets, function(g) zmean(g, mat)); rownames(imm) <- colnames(mat)
  myelo <- zmean(myeloid_proxy_genes, mat); names(myelo) <- colnames(mat)
  dc_full <- sapply(deconv, function(g) zmean(g, mat)); rownames(dc_full) <- colnames(mat)

  k <- intersect(names(f2), rownames(imm)); f2 <- f2[k]; imm <- imm[k, , drop = FALSE]
  myelo <- myelo[k]; dc_full <- dc_full[k, , drop = FALSE]

  ## ---- L0 归档口径复现 ----
  L0 <- do.call(rbind, lapply(colnames(imm), function(sig) data.frame(
    cohort = cohort, signature = sig, n = length(k),
    rho = sp(f2, imm[, sig]), p = pval_sp(f2, imm[, sig]))))
  rownames(L0) <- NULL

  ## ---- L1 组成校正 ----
  L1 <- do.call(rbind, lapply(colnames(imm), function(sig) {
    ci1 <- boot_pS(f2, imm[, sig], imm[, "cd8"])
    ci2 <- boot_pS2(f2, imm[, sig], imm[, "cd8"], myelo)
    data.frame(cohort = cohort, signature = sig, n = length(k),
      rho_main = sp(f2, imm[, sig]),
      rho_cd8_adj = pS(f2, imm[, sig], imm[, "cd8"]), ci_cd8_adj = fmt_ci(ci1),
      rho_cd8_myeloid_adj = pS2(f2, imm[, sig], imm[, "cd8"], myelo), ci_cd8_myeloid_adj = fmt_ci(ci2))
  }))
  rownames(L1) <- NULL

  ## ---- L2 marker-disjoint 重打分 ----
  f2_local <- ssgsea_score(c2, mat)
  f2_dis   <- ssgsea_score(c2_dis, mat)
  imm_dis  <- sapply(sets, function(g) zmean(setdiff(g, c2), mat)); rownames(imm_dis) <- colnames(mat)
  kv <- intersect(names(f2), names(f2_local))
  val_local <- sp(f2[kv], f2_local[kv])
  cat(sprintf("[%s] local ssGSEA(C2) vs archived full-C2 FOLR2 score: rho=%.4f (n=%d)\n",
              cohort, val_local, length(kv)))
  kk <- intersect(colnames(mat), rownames(imm))
  L2 <- do.call(rbind, lapply(names(sets), function(sig) {
    y_dis <- imm_dis[kk, sig]
    data.frame(cohort = cohort, signature = sig, n = length(kk),
      rho_main_local = sp(f2_local[kk], imm_dis[kk, sig]),
      rho_md = if (all(is.finite(y_dis))) sp(f2_dis[kk], y_dis) else NA_real_,
      rho_md_cd8adj = if (all(is.finite(y_dis))) pS(f2_dis[kk], y_dis, imm_dis[kk, "cd8"]) else NA_real_,
      rho_md_cd8_myeloid_adj = if (all(is.finite(y_dis)))
        pS2(f2_dis[kk], y_dis, imm_dis[kk, "cd8"], myelo[kk]) else NA_real_)
  }))
  rownames(L2) <- NULL

  ## ---- L3 组成混杂的直接度量 ----
  L3 <- data.frame(cohort = cohort, n = length(kk),
    rho_folr2_vs_myeloid_proxy = sp(f2_local[kk], myelo[kk]),
    rho_folr2_vs_cd8 = sp(f2_local[kk], imm_dis[kk, "cd8"]),
    rho_myeloid_proxy_vs_cd8 = sp(myelo[kk], imm_dis[kk, "cd8"]),
    rho_folr2_vs_M2mac_shared4 = sp(f2_local[kk], dc_full[kk, "M2_mac"]))
  rownames(L3) <- NULL

  ## ---- L4 去卷积型细胞类型 vs FOLR2（归档 M5a_deconv 口径复现 + 组成校正） ----
  dc_d <- sapply(deconv, function(g) zmean(g, mat)); rownames(dc_d) <- colnames(mat)
  dc_d <- dc_d[kk, , drop = FALSE]
  L4 <- do.call(rbind, lapply(colnames(dc_d), function(ct) data.frame(
    cohort = cohort, cell_type = ct, n = length(kk),
    rho_main = sp(f2_local[kk], dc_d[kk, ct]),
    rho_cd8_myeloid_adj = pS2(f2_local[kk], dc_d[kk, ct], imm_dis[kk, "cd8"], myelo[kk]))))
  rownames(L4) <- NULL

  list(L0 = L0, L1 = L1, L2 = L2, L3 = L3, L4 = L4, val_local = val_local,
       imm = imm, myelo = myelo, f2_local = f2_local, f2_dis = f2_dis, imm_dis = imm_dis,
       dc_full = dc_full, samples = k)
}

tcga <- run_all("TCGA", vst, f2_tcga$folr2, f2_tcga$sample, "C2 ssGSEA (archived M3a)")
gse  <- run_all("GSE39582", em, f2_gse$folr2tam_ssgsea, f2_gse$sample,
                "C2 ssGSEA (archived M3b)")

cat("\n== L0 归档口径复现（对比 M5a_D3_folr2_vs_signatures.csv）==\n")
print(rbind(tcga$L0, gse$L0))

## TCGA gate 变体（P8 口径）的组成校正
tc <- readRDS(file.path(P8, "P8_tcga_scores.rds"))
sids <- intersect(rownames(tc$imm), names(tc$folr2_c2))
vr <- list()
for (v in names(tc$var_scores)) {
  fv <- tc$var_scores[[v]]
  for (sig in c("exhaustion","Treg","cytotox","cd8")) {
    vr[[paste(v, sig)]] <- data.frame(cohort = "TCGA", expression = paste0("C2 ssGSEA (", v, ")"),
      signature = sig, n = length(sids),
      rho_main = sp(fv[sids], tc$imm[sids, sig]),
      rho_cd8_adj = pS(fv[sids], tc$imm[sids, sig], tc$imm[sids, "cd8"]),
      rho_cd8_myeloid_adj = pS2(fv[sids], tc$imm[sids, sig], tc$imm[sids, "cd8"], tcga$myelo[sids]),
      ci_cd8_adj = "", ci_cd8_myeloid_adj = "")
  }
}
vrdf <- do.call(rbind, vr); rownames(vrdf) <- NULL

## ---------- 写出 ----------
write.csv(rbind(tcga$L0, gse$L0), file.path(RES, "H0_archive_reproduction.csv"), row.names = FALSE)
write.csv(rbind(tcga$L1, gse$L1), file.path(RES, "H1_composition_adjusted.csv"), row.names = FALSE)
write.csv(rbind(tcga$L2, gse$L2), file.path(RES, "H2_marker_disjoint_rescoring.csv"), row.names = FALSE)
write.csv(rbind(tcga$L3, gse$L3), file.path(RES, "H3_composition_confounding.csv"), row.names = FALSE)
write.csv(rbind(tcga$L4, gse$L4), file.path(RES, "H4_deconv_celltype_adjusted.csv"), row.names = FALSE)
write.csv(vrdf, file.path(RES, "H5_TCGA_gate_variant_composition_adjusted.csv"), row.names = FALSE)

con <- file(file.path(RES, "H_H2a_construct_summary.md"), "w")
w <- function(...) writeLines(c(...), con)
w("# H2a 构念分离检验：共享 marker / 组成混杂", "",
  sprintf("- C2 签名（FOLR2+ TAM，q<0.01 且 log2FC>0.5）：%d 个基因", length(c2)),
  sprintf("- marker-disjoint 版本（剔除全部免疫/去卷积标记）：%d 个基因（移除 %s）", length(c2_dis),
          paste(setdiff(c2, c2_dis), collapse = ",")),
  sprintf("- 髓系含量代理：M1_mac + Monocyte 的 %d 个标记（与 C2 共享 %d 个）",
          length(myeloid_proxy_genes), length(intersect(myeloid_proxy_genes, c2))),
  "- 校正方法：秩偏相关（rank-partial Spearman），bootstrap B=1000 有放回抽样，seed=20261122",
  "- 队列：TCGA n=624（VST 缓存）、GSE39582 n=585（归档表达对象）", "",
  "## L0 归档口径复现（FOLR2 = 归档 full-C2 ssGSEA；免疫签名 = zmean）", "",
  "| 队列 | 签名 | n | ρ | p | 归档 M5a_D3 ρ |", "|---|---|---|---|---|---|")
arch_d3 <- read.csv(file.path(ARCH, "M5_mechanism/M5a_D3_folr2_vs_signatures.csv"))
for (df in list(tcga$L0, gse$L0)) for (i in seq_len(nrow(df))) {
  a <- arch_d3$spearman_rho[arch_d3$cohort == df$cohort[i] &
                              tolower(arch_d3$feature) == tolower(df$signature[i])]
  w(sprintf("| %s | %s | %d | %.3f | %.2g | %s |", df$cohort[i], df$signature[i], df$n[i],
            df$rho[i], df$p[i], if (length(a)) sprintf("%.3f", a) else "-"))
}
w("", "## L1 组成校正", "",
  "| 队列 | 签名 | n | 主分析 ρ | CD8 校正后 ρ | 95% CI | CD8+髓系校正后 ρ | 95% CI |",
  "|---|---|---|---|---|---|---|---|")
for (df in list(tcga$L1, gse$L1)) for (i in seq_len(nrow(df)))
  w(sprintf("| %s | %s | %d | %.3f | %.3f | %s | %.3f | %s |", df$cohort[i], df$signature[i],
    df$n[i], df$rho_main[i], df$rho_cd8_adj[i], df$ci_cd8_adj[i],
    df$rho_cd8_myeloid_adj[i], df$ci_cd8_myeloid_adj[i]))
w("", "## L2 marker-disjoint 重打分", "",
  sprintf("- TCGA 本机 ssGSEA(C2) 与归档 full-C2 分数一致：ρ=%.4f", tcga$val_local),
  sprintf("- GSE39582 本机 ssGSEA(C2) 与归档 full-C2 分数一致：ρ=%.4f", gse$val_local), "",
  "| 队列 | 签名 | n | 主分析 ρ | marker-disjoint ρ | +CD8 校正 | +CD8+髓系校正 |",
  "|---|---|---|---|---|---|---|")
for (df in list(tcga$L2, gse$L2)) for (i in seq_len(nrow(df)))
  w(sprintf("| %s | %s | %d | %.3f | %s | %s | %s |", df$cohort[i], df$signature[i], df$n[i],
    df$rho_main_local[i],
    ifelse(is.na(df$rho_md[i]), "不可估计", sprintf("%.3f", df$rho_md[i])),
    ifelse(is.na(df$rho_md_cd8adj[i]), "不可估计", sprintf("%.3f", df$rho_md_cd8adj[i])),
    ifelse(is.na(df$rho_md_cd8_myeloid_adj[i]), "不可估计", sprintf("%.3f", df$rho_md_cd8_myeloid_adj[i]))))
w("", "## L3 组成混杂的直接度量", "",
  "| 队列 | n | FOLR2 vs 髓系代理 ρ | FOLR2 vs CD8 ρ | 髓系代理 vs CD8 ρ | FOLR2 vs M2_mac(4 个 C2 共享标记) ρ |",
  "|---|---|---|---|---|---|")
for (df in list(tcga$L3, gse$L3))
  w(sprintf("| %s | %d | %.3f | %.3f | %.3f | %.3f |", df$cohort[1], df$n[1],
    df$rho_folr2_vs_myeloid_proxy[1], df$rho_folr2_vs_cd8[1],
    df$rho_myeloid_proxy_vs_cd8[1], df$rho_folr2_vs_M2mac_shared4[1]))
w("", "## L4 去卷积型细胞类型：FOLR2 相关及其组成校正后", "",
  "| 队列 | 细胞类型 | n | 主分析 ρ | CD8+髓系校正后 ρ |", "|---|---|---|---|---|")
for (df in list(tcga$L4, gse$L4)) for (i in seq_len(nrow(df)))
  w(sprintf("| %s | %s | %d | %.3f | %.3f |", df$cohort[i], df$cell_type[i], df$n[i],
    df$rho_main[i], df$rho_cd8_myeloid_adj[i]))
w("", "## L5 TCGA gate 变体的组成校正后 ρ", "",
  "| 变体 | 签名 | 主分析 ρ | CD8 校正后 | CD8+髓系校正后 |", "|---|---|---|---|---|")
for (i in seq_len(nrow(vrdf)))
  w(sprintf("| %s | %s | %.3f | %.3f | %.3f |", vrdf$expression[i], vrdf$signature[i],
    vrdf$rho_main[i], vrdf$rho_cd8_adj[i], vrdf$rho_cd8_myeloid_adj[i]))
w("", "注：CD8 协变量取 CD8A/CD8B 的 z 均值，二者均不在 C2 内，故该校正不与 FOLR2+ 评分循环；",
  "髓系含量代理取 M1_mac + Monocyte 标记（与 C2 零共享），用于扣除整体髓系浸润的组成效应；",
  "M2_mac 的 4 个标记（CD163/CD5L/MRC1/MSR1）全部落在 C2 内，只能作上界参考，不能作校正协变量。")
close(con)
cat("\nwrote H0-H5 csv and H_H2a_construct_summary.md\n")
