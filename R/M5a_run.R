# M5a_run.R — D3: FOLR2+ TAM评分 vs 免疫特征（耗竭/细胞毒/Treg/CD8）关联
# TCGA-COAD/READ + GSE39582外部验证；Spearman + BH FDR
# 去卷积：CIBERSORTx不可用（Docker受限），改用GSVA ssGSEA + 经典标记基因集（记录DEVIATIONS D5）
# checkpoint: /workspace/M5_objects/*.rds 存在则跳过
suppressMessages({library(data.table); library(GSVA); library(GEOquery)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M5_mechanism")
wdir   <- "/workspace/M5_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE); dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE])))
}
sets <- list(cytotox = c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion = c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             treg = c("FOXP3","IL2RA","CCR8"),
             cd8 = c("CD8A","CD8B"))
sig_genes_single <- c("PDCD1","TIGIT","LAG3","HAVCR2","GZMB","PRF1","FOXP3","CD8A","CD8B","IFNG")

## ---------- TCGA ----------
ck_tcga <- file.path(wdir, "M5a_tcga_scores.rds")
if (file.exists(ck_tcga)) {
  tc <- readRDS(ck_tcga); cat("checkpoint: TCGA scores loaded\n")
} else {
  vst <- readRDS("/workspace/M3_objects/tcga_vst.rds")
  f2s <- fread(file.path(base, "03_outputs/M3_wgcna/M3a_tcga_folr2tam_score.csv"))
  folr2 <- f2s$folr2tam_ssgsea; names(folr2) <- f2s$patient
  imm <- sapply(sets, function(g) zmean(g, vst))
  rownames(imm) <- colnames(vst)
  sing <- sapply(intersect(sig_genes_single, rownames(vst)), function(g) vst[g, ])
  tc <- list(folr2 = folr2[rownames(imm)], imm = imm, single = t(sing))
  saveRDS(tc, ck_tcga); cat("TCGA scores computed & checkpointed:", nrow(imm), "samples\n")
}

## ---------- GSE39582 ----------
ck_ext <- file.path(wdir, "M5a_ext_scores.rds")
if (file.exists(ck_ext)) {
  ex <- readRDS(ck_ext); cat("checkpoint: GSE39582 scores loaded\n")
} else {
  d <- readRDS("/mnt/shared-workspace/M3_objects/GSE39582_es.rds")
  em <- d$expr; pd <- d$pdata
  gpl <- getGEO("GPL570", destdir = wdir)
  gpld <- as.data.frame(Table(gpl))
  sy <- gpld$`Gene Symbol`; names(sy) <- gpld$ID
  sy <- sy[rownames(em)]; okp <- !is.na(sy) & sy != ""
  em <- em[okp, ]; sy <- sy[okp]
  mo <- order(-rowMeans(em)); em <- em[mo, ]; sy <- sy[mo]
  em <- em[!duplicated(sy), ]; rownames(em) <- sy[!duplicated(sy)]
  f2b <- fread(file.path(base, "03_outputs/M3_wgcna/M3b_gse39582_folr2tam_score.csv"))
  folr2e <- f2b$folr2tam_ssgsea; names(folr2e) <- f2b$sample
  imm <- sapply(sets, function(g) zmean(g, em)); rownames(imm) <- colnames(em)
  sing <- sapply(intersect(sig_genes_single, rownames(em)), function(g) em[g, ])
  ex <- list(folr2 = folr2e[colnames(em)], imm = imm, single = t(sing))
  saveRDS(ex, ck_ext); cat("GSE39582 scores computed & checkpointed:", nrow(imm), "samples\n")
}

## ---------- D3 相关分析 ----------
d3_one <- function(obj, label) {
  s <- intersect(names(obj$folr2), rownames(obj$imm))
  res <- rbindlist(lapply(colnames(obj$imm), function(cn) {
    ct <- suppressWarnings(cor.test(obj$folr2[s], obj$imm[s, cn], method = "spearman"))
    data.frame(cohort = label, feature = cn, n = length(s),
               spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value)
  }))
  sg <- intersect(colnames(obj$single), sig_genes_single)
  res <- rbind(res, rbindlist(lapply(sg, function(g) {
    v <- obj$single[s, g]
    ok <- is.finite(v) & is.finite(obj$folr2[s])
    ct <- suppressWarnings(cor.test(obj$folr2[s][ok], v[ok], method = "spearman"))
    data.frame(cohort = label, feature = paste0("gene_", g), n = sum(ok),
               spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value)
  })))
  res[, p_adj_BH := p.adjust(p, method = "BH")]
  res
}
d3 <- rbind(d3_one(tc, "TCGA"), d3_one(ex, "GSE39582"))
setorder(d3, cohort, p_adj_BH)
print(d3)
fwrite(d3, file.path(outdir, "M5a_D3_folr2_vs_signatures.csv"), row.names = FALSE)

## ---------- 去卷积替代：ssGSEA 经典免疫细胞标记集（TCGA） ----------
ck_dc <- file.path(wdir, "M5a_deconv_scores.rds")
cell_sets <- list(
  CD8_Tcell  = c("CD8A","CD8B","GZMK","GZMA"),
  Treg       = c("FOXP3","IL2RA","CTLA4","IKZF2"),
  NK_cell    = c("NCAM1","NCR1","KLRD1","KLRF1"),
  B_cell     = c("MS4A1","CD79A","CD79B","BANK1"),
  M1_mac     = c("IL1B","NLRP3","CXCL9","CXCL10","IDO1"),
  M2_mac     = c("MRC1","CD163","MSR1","CD5L"),
  Monocyte   = c("S100A8","S100A9","LYZ","VCAN"),
  DC         = c("CLEC9A","CD1C","FCER1A","BATF3"),
  Neutrophil = c("CEACAM8","CSF3R","FPR1","S100A12"))
if (file.exists(ck_dc)) {
  dc <- readRDS(ck_dc); cat("checkpoint: deconv scores loaded\n")
} else {
  vst <- readRDS("/workspace/M3_objects/tcga_vst.rds")
  vst2 <- vst[rowSums(vst > 1) > ncol(vst) * 0.1, ]  # 过滤低表达，提速
  gp <- lapply(cell_sets, function(g) intersect(g, rownames(vst2)))
  gp <- gp[sapply(gp, length) >= 3]
  par_gsva <- ssgseaParam(exprData = as.matrix(vst2), geneSets = gp)
  dc <- gsva(par_gsva)
  dc <- t(dc)  # 样本 x 细胞
  saveRDS(dc, ck_dc); cat("deconv ssGSEA done:", nrow(dc), "samples\n")
}
s <- intersect(names(tc$folr2), rownames(dc))
res_dc <- rbindlist(lapply(colnames(dc), function(cn) {
  ct <- suppressWarnings(cor.test(tc$folr2[s], dc[s, cn], method = "spearman"))
  data.frame(cohort = "TCGA", cell_type = cn, n = length(s),
             spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value)
}))
res_dc[, p_adj_BH := p.adjust(p, method = "BH")]
print(res_dc)
fwrite(res_dc, file.path(outdir, "M5a_deconv_folr2_vs_celltypes.csv"), row.names = FALSE)

write("M5a complete", file.path(outdir, ".done_m5a"))
cat("M5a complete\n")
