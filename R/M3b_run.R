# M3b_run.R — GSE39582 (GPL570, 585样本) 外部验证：FOLR2+签名评分与M3a模块活性
suppressMessages({library(GEOquery); library(GSVA); library(data.table)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M3_wgcna")
wdir   <- "/workspace/M3_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

esf <- file.path(wdir, "GSE39582_es.rds")
if (!file.exists(esf)) {
  g <- getGEO("GSE39582", GSEMatrix = TRUE, destdir = wdir)
  saveRDS(list(expr = exprs(g[[1]]), pdata = pData(g[[1]])), esf)
}
d <- readRDS(esf)
em <- d$expr; pd <- d$pdata
cat("GSE39582:", nrow(em), "probes x", ncol(em), "samples\n")

# probe -> symbol
gpl <- getGEO("GPL570", destdir = wdir)
gpld <- as.data.frame(Table(gpl))
symv <- gpld$`Gene Symbol`
names(symv) <- gpld$ID
sy <- symv[rownames(em)]
ok <- !is.na(sy) & sy != ""
em <- em[ok, ]; sy <- sy[ok]
# collapse: keep probe with max mean per symbol
mo <- order(-rowMeans(em))
em <- em[mo, ]; sy <- sy[mo]
keep <- !duplicated(sy)
em <- em[keep, ]; rownames(em) <- sy[keep]
cat("after collapse:", nrow(em), "unique symbols\n")

# FOLR2+ ssGSEA
sigf <- fread(file.path(base, "03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"))
sig_genes <- sigf[sigf$p_val_adj < 0.01 & sigf$avg_log2FC > 0.5, ]$gene
sg <- intersect(sig_genes, rownames(em))
cat("signature genes on GPL570:", length(sg), "of", length(sig_genes), "\n")
sspar <- ssgseaParam(as.matrix(em), list(FOLR2TAM = sg))
ss <- gsva(sspar, verbose = FALSE)
folr2 <- ss["FOLR2TAM", ]

# module activity: mean z of top-20 kME hub genes per module
hub <- fread(file.path(outdir, "M3a_hub_genes.csv"))
act <- lapply(split(hub, hub$module), function(h) {
  g <- intersect(h$gene, rownames(em))
  if (length(g) < 5) return(NULL)
  z <- t(scale(t(em[g, , drop = FALSE])))
  colMeans(z)
})
act <- act[!sapply(act, is.null)]
modcor <- do.call(rbind, lapply(names(act), function(md) {
  a <- act[[md]][names(folr2)]
  cr <- suppressWarnings(cor(a, folr2, method = "spearman",
                             use = "pairwise.complete.obs"))
  pv <- suppressWarnings(cor.test(a, folr2, method = "spearman",
                                  use = "pairwise.complete.obs")$p.value)
  data.frame(module = md, spearman_rho = round(cr, 3), p = signif(pv, 3))
}))
modcor$p_bh <- pmin(1, modcor$p * nrow(modcor))
fwrite(modcor, file.path(outdir, "M3b_gse39582_module_validation.csv"), row.names = FALSE)
cat("module validation:\n"); print(modcor)

fwrite(data.frame(sample = colnames(em), folr2tam_ssgsea = as.numeric(folr2)),
       file.path(outdir, "M3b_gse39582_folr2tam_score.csv"), row.names = FALSE)
write("M3b complete", file.path(outdir, ".done_m3b"))
cat("M3b complete\n")
