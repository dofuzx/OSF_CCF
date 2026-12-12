# =====================================================================
# 遗留第3项（对齐版）：用 V12 头条同一口径（归档 full-C2 FOLR2 score +
# 本地 VST zmean 免疫签名），对比沉积对象(缺6基因)与补全后完整基因集对象的
# 四个头条 ρ。输出可直接替换 V12 头条的候选值 + 调整阶梯。
# 输入均为已沉积制品；只读 F 盘；输出仅落 D 盘。2026-12-11
# =====================================================================
suppressPackageStartupMessages({library(data.table)})
options(stringsAsFactors = FALSE)
BASE  <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
CACHE <- file.path(BASE, "P8/_tcga_cache")
OUT   <- file.path(BASE, "output")
ARCH  <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/03_outputs"
MISSING <- c("GZMB","PRF1","NKG7","LAG3","LAYN","IL2RA")

sp <- function(x, y) suppressWarnings(cor(x, y, method="spearman"))
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat)); if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop=FALSE])))
}
sets <- list(cytotox=c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion=c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             treg=c("FOXP3","IL2RA","CCR8"),
             cd8=c("CD8A","CD8B"))

## 归档 full-C2 FOLR2 分数（V12 头条口径）
f2 <- read.csv(file.path(ARCH, "M3_wgcna/M3a_tcga_folr2tam_score.csv"))
names(f2)[1] <- "sample"; names(f2)[2] <- "folr2"
f2 <- f2[!duplicated(f2$sample), ]; f2v <- setNames(f2$folr2, f2$sample)

## 两个 VST：沉积(缺6基因) vs 补全完整基因集
vst_dep <- as.matrix(readRDS(file.path(CACHE, "tcga_vst.rds")))
vst_full <- as.matrix(readRDS(file.path(OUT, "rebuilt_tcga_vst_full_geneset.rds")))
cat("沉积 VST:", nrow(vst_dep), "x", ncol(vst_dep), "\n")
cat("补全 VST:", nrow(vst_full), "x", ncol(vst_full), "\n")

rows <- list()
for (s in names(sets)) {
  idep <- zmean(sets[[s]], vst_dep)
  ifull <- zmean(sets[[s]], vst_full)
  k <- intersect(names(f2v), intersect(names(idep), names(ifull)))
  f <- f2v[k]
  rho_dep <- sp(f, idep[k]); rho_full <- sp(f, ifull[k])
  rows[[length(rows)+1]] <- data.table(signature=s, n=length(k),
    rho_deposited_6missing=rho_dep, rho_full_geneset=rho_full,
    delta=rho_full-rho_dep,
    genes_full=paste(intersect(sets[[s]], rownames(vst_full)), collapse=","),
    genes_dep=paste(intersect(sets[[s]], rownames(vst_dep)), collapse=","))
}
cmp <- rbindlist(rows)
fwrite(cmp, file.path(OUT, "TCGA_headline_deposited_vs_fullgeneset.csv"))
cat("\n== V12头条口径：沉积(缺6基因) vs 完整基因集 ==\n")
print(cmp, digits=6)

## 核对：沉积态应复现 H0 的 0.684/0.700/0.319/0.429
cat("\n核对沉积态是否复现 H0_archive_reproduction (0.319/0.684/0.700/0.429):\n")
for (i in seq_len(nrow(cmp))) cat(sprintf("  %-10s %.4f\n", cmp$signature[i], cmp$rho_deposited_6missing[i]))
cat("\nDONE\n")
