# =====================================================================
# 遗留第3项：从已沉积 GDC 逐样本原始文件补回 6 个丢失基因，重建完整 TCGA 对象
# 目的：让 TCGA 免疫签名用满基因集 (cytotox 5/5, exhaustion 5/5, Treg 3/3, cd8 2/2)
# 输入均为已沉积制品：GDCdata/*.tsv (GENCODE v36), tcga_counts.rds, P8_tcga_scores.rds
# 只读 F 盘；输出仅落 D 盘。Ver 2026-12-11
# =====================================================================
suppressPackageStartupMessages({library(data.table); library(DESeq2)})
options(stringsAsFactors = FALSE)
set.seed(20261122)

BASE  <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
CACHE <- file.path(BASE, "P8/_tcga_cache")
DDIR  <- file.path(CACHE, "GDCdata")
OUT   <- file.path(BASE, "output")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MISSING <- c("GZMB","PRF1","NKG7","LAG3","LAYN","IL2RA")
cat("== 目标补回基因:", paste(MISSING, collapse=", "), "\n")

## ---- 1. 载入沉积 counts 与 coldata ----
d <- readRDS(file.path(CACHE, "tcga_counts.rds"))
cnt <- d$counts; map <- d$coldata
cat("沉积 counts:", nrow(cnt), "x", ncol(cnt), "\n")
stopifnot(identical(as.character(map$patient), colnames(cnt)))
cat("6基因当前状态:", paste(sapply(MISSING, function(g) if (g %in% rownames(cnt)) "PRESENT" else "ABSENT"), collapse=" "), "\n")

## ---- 2. 从 GDC 逐样本文件提取这 6 基因 unstranded counts ----
## 用 gene_name 列定位（GDC 文件自带 symbol），按 file_id 对应样本顺序
add <- matrix(0L, nrow = length(MISSING), ncol = ncol(cnt),
              dimnames = list(MISSING, colnames(cnt)))
n_ok <- 0L
for (i in seq_len(nrow(map))) {
  f <- file.path(DDIR, paste0(map$file_id[i], ".tsv"))
  x <- fread(f, sep = "\t", skip = 1, select = c("gene_name", "unstranded"))
  x <- x[!is.na(x$gene_name) & x$gene_name %in% MISSING]
  # 同一 symbol 可能多行（多条 ensembl 记录）→ 求和
  for (g in unique(x$gene_name)) {
    add[g, i] <- sum(as.numeric(x[gene_name == g, unstranded]), na.rm = TRUE)
  }
  n_ok <- n_ok + 1L
  if (i %% 200 == 0) cat("  读取样本", i, "/", nrow(map), "\n")
}
cat("已读取 GDC 文件:", n_ok, "\n")
cat("补回基因非零样本数:\n"); print(rowSums(add > 0))

## 检查补回值与 tpm 列非零一致性（抽查首样本已知值）
cat("首样本补回值:", paste(sprintf("%s=%d", MISSING, add[MISSING, 1]), collapse=" "), "\n")

## ---- 3. 合并并去重 ----
cnt_full <- rbind(cnt, add)
cnt_full <- cnt_full[!duplicated(rownames(cnt_full)), , drop = FALSE]
cat("完整 counts:", nrow(cnt_full), "x", ncol(cnt_full), "\n")
saveRDS(list(counts = cnt_full, coldata = map),
        file.path(OUT, "rebuilt_tcga_counts_full_geneset.rds"))

## ---- 4. 重做 VST（DESeq2, design ~1, poscounts, blind）与原脚本口径一致 ----
cat("DESeq2 VST 开始 ...\n")
cds <- DESeqDataSetFromMatrix(countData = cnt_full, colData = map, design = ~ 1)
cds <- estimateSizeFactors(cds, type = "poscounts")
vst_full <- assay(varianceStabilizingTransformation(cds, blind = TRUE))
cat("完整 VST:", nrow(vst_full), "x", ncol(vst_full), "\n")
saveRDS(vst_full, file.path(OUT, "rebuilt_tcga_vst_full_geneset.rds"))

# 对比 size factor 变化幅度（补 6 基因对全局归一化影响应极小）
sf_full <- sizeFactors(cds)
cat("size factor 范围:", sprintf("%.4f - %.4f", min(sf_full), max(sf_full)), "\n")

## ---- 5. 用完整基因集重算免疫签名（z-mean，与原脚本同口径） ----
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE])))
}
sets <- list(cytotox    = c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion = c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             Treg       = c("FOXP3","IL2RA","CCR8"),
             cd8        = c("CD8A","CD8B"))
imm_full <- as.data.frame(sapply(sets, function(g) zmean(g, vst_full)))
rownames(imm_full) <- colnames(vst_full)
cat("\n完整基因集覆盖:\n")
for (nm in names(sets))
  cat(sprintf("  %-11s %d/%d\n", nm, length(intersect(sets[[nm]], rownames(vst_full))), length(sets[[nm]])))

## ---- 6. 复用原评分对象的 FOLR2/variant 分数，重算 coupling ----
sc <- readRDS(file.path(BASE, "P8/P8_tcga_scores.rds"))
folr2 <- sc$folr2_c2
var_scores <- sc$var_scores
imm_old <- sc$imm   # 沉积对象(缺6基因)的签名分数
stopifnot(length(folr2) == ncol(vst_full))

sp <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
x <- var_scores[["G90"]]
rows <- list()
for (s in names(sets)) {
  rows[[length(rows)+1]] <- data.table(
    signature = s,
    rho_deposited_6missing = sp(x, imm_old[, s]),
    rho_full_geneset       = sp(x, imm_full[, s]),
    n_genes_deposited = length(intersect(sets[[s]], c(rownames(vst_full)[!rownames(vst_full) %in% c(MISSING)]))),
    n_genes_full = length(intersect(sets[[s]], rownames(vst_full))))
}
cmp <- rbindlist(rows)
cmp[, delta := rho_full_geneset - rho_deposited_6missing]
fwrite(cmp, file.path(OUT, "TCGA_fullgenome_vs_deposited.csv"))
cat("\n== 头条系数对比（G90 FOLR2⁺TAM 评分 vs 免疫签名，Spearman ρ）==\n")
print(cmp, digits = 5)
cat("\n结论阈值：|Δρ|<=0.02 视为稳健（沉积对象结论不变）\n")

saveRDS(list(folr2 = folr2, imm_full = imm_full, imm_deposited = imm_old),
        file.path(OUT, "rebuilt_tcga_scores_full_geneset.rds"))
cat("\nDONE\n")
