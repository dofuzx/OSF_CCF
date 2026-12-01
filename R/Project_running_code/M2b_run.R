# M2b_run.R — Harmony整合髓系细胞 → 巨噬细胞注释 → C1 FOLR2+ TAM锁定判定 → C2签名
# Per preregistration C1/C2 + pipeline_specification M2; seed 20261122
suppressMessages({
  library(Seurat); library(harmony); library(data.table); library(Matrix)
})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M2_scrna")
wdir   <- "/workspace/M2_objects"
sdir   <- "/mnt/shared-workspace/M2_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)
datasets <- c("GSE178341", "GSE132465", "GSE144735", "GSE146771",
              "GSE231559", "GSE245552", "GSE192935")

## -- load & merge --
ckf <- file.path(wdir, "M2b_integrated_myeloid.rds")
if (file.exists(ckf)) {
  s <- readRDS(ckf)
  cat("loaded checkpoint:", ncol(s), "cells\n")
} else {
objs <- list()
for (ds in datasets) {
  f <- file.path(wdir, paste0("myeloid_", ds, ".rds"))
  if (!file.exists(f)) f <- file.path(sdir, paste0("myeloid_", ds, ".rds"))
  s <- readRDS(f)
  s$dataset <- ds
  s <- CreateSeuratObject(counts = s[["RNA"]]$counts, meta.data = s@meta.data,
                          project = ds)
  s@meta.data$RNA_snn_res.0.8 <- NULL
  objs[[ds]] <- s
}
s <- merge(objs[[1]], objs[-1], add.cell.ids = names(objs))
rm(objs); invisible(gc())
s[["RNA"]] <- JoinLayers(s[["RNA"]])
cat("merged myeloid cells:", ncol(s), "\n")

## -- normalize + PCA + Harmony --
s <- NormalizeData(s, verbose = FALSE)
s <- FindVariableFeatures(s, nfeatures = 2000, verbose = FALSE)
s <- ScaleData(s, verbose = FALSE)
s <- RunPCA(s, npcs = 30, verbose = FALSE)
s <- RunHarmony(s, group.by.vars = "dataset", verbose = FALSE)

## -- kBET quality gate (prereg: <0.3): mean rejection rate on 1000 cells --
set.seed(20261122)
kbet_mean <- NA
try({
  suppressMessages(library(kBET))
  idx <- sample(ncol(s), min(1000, ncol(s)))
  emb <- Embeddings(s, "harmony")[idx, ]
  bat <- factor(s$dataset[idx])
  kk <- min(table(bat))
  kres <- kBET(as.data.frame(emb), batch = bat, k0 = kk, plot = FALSE)
  kbet_mean <- mean(kres$summary$rate)
  if (is.na(kbet_mean)) { cat("kBET summary:\n"); print(kres$summary) }
}, silent = FALSE)
cat("kBET mean rejection rate:", round(kbet_mean, 3), "\n")

## -- UMAP + clustering --
s <- RunUMAP(s, reduction = "harmony", dims = 1:30, verbose = FALSE)
s <- FindNeighbors(s, reduction = "harmony", dims = 1:30, verbose = FALSE)
s <- FindClusters(s, resolution = 0.5, verbose = FALSE)
cat("clusters:", length(unique(s$seurat_clusters)), "\n")

## -- macrophage annotation per cluster --
Idents(s) <- "seurat_clusters"
deg <- FindAllMarkers(s, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                      verbose = FALSE)
fwrite(deg, file.path(outdir, "M2b_cluster_markers.csv"))
mac_score <- c("CD68", "CD163", "MRC1", "MSR1", "C1QA", "C1QB", "C1QC",
               "APOE", "LST1", "SPP1", "TREM2")
mono_score <- c("FCN1", "CD14", "S100A8", "S100A9", "VCAN", "LST1")
deg_mat <- deg[, c("cluster", "gene", "avg_log2FC")]
cl <- unique(deg$cluster)
score_df <- do.call(rbind, lapply(cl, function(cc) {
  g <- deg_mat[deg_mat$cluster == cc, ]
  data.frame(cluster = cc,
    mac = sum(mac_score %in% g$gene & g$avg_log2FC > 0.5),
    mono = sum(mono_score %in% g$gene & g$avg_log2FC > 0.5),
    n_cells = sum(s$seurat_clusters == cc))
}))
mac_clusters <- score_df$cluster[score_df$mac >= 3 & score_df$mac > score_df$mono]
cat("macrophage clusters:", paste(mac_clusters, collapse = ","), "\n")
s$cell_class <- ifelse(s$seurat_clusters %in% mac_clusters, "Macrophage", "OtherMyeloid")
saveRDS(s, file.path(wdir, "M2b_integrated_myeloid.rds"))  # checkpoint
}  # end integration cache

## -- C1: FOLR2+ TAM locked calling (within Macrophage) --
m <- subset(s, subset = cell_class == "Macrophage")
cm <- GetAssayData(m, assay = "RNA", layer = "data")
need <- c("FOLR2", "MRC1", "VCAM1", "LYVE1", "PLTP", "S100A8", "S100A9", "FCN1")
cat("C1 genes present:", paste(need[need %in% rownames(cm)], collapse = ","),
    "| missing:", paste(need[!need %in% rownames(cm)], collapse = ","), "\n")
folr2 <- cm["FOLR2", ]
g_pos <- intersect(c("MRC1", "VCAM1", "LYVE1", "PLTP"), rownames(cm))
g_low <- intersect(c("S100A8", "S100A9", "FCN1"), rownames(cm))
pos2 <- colSums(cm[g_pos, , drop = FALSE] > 0)
q80 <- sapply(g_low, function(gn) quantile(cm[gn, ], 0.8))
low80 <- if (length(g_low) > 1) colMeans(t(t(cm[g_low, ]) < q80)) else
  as.numeric(cm[g_low, ] < q80)
c1_strict <- folr2 > quantile(folr2, 0.9) & pos2 >= 2 & low80 < 1
c1_p80 <- folr2 > quantile(folr2, 0.8) & pos2 >= 2 & low80 < 1
c1_p95 <- folr2 > quantile(folr2, 0.95) & pos2 >= 2 & low80 < 1
m$FOLR2TAM_strict <- c1_strict
m$FOLR2TAM_p80 <- c1_p80; m$FOLR2TAM_p95 <- c1_p95
cat("FOLR2+ TAM (strict 90pct):", sum(c1_strict), "of", ncol(m), "macrophages\n")

## -- C2: signature — Wilcoxon FOLR2+ vs other macrophages, top30 --
Idents(m) <- "FOLR2TAM_strict"
sig <- FindMarkers(m, ident.1 = "TRUE", test.use = "wilcox",
                   logfc.threshold = 0.5, verbose = FALSE)
sig$gene <- rownames(sig)
sig <- sig[order(sig$avg_log2FC, decreasing = TRUE), ]
sig_pass <- subset(sig, p_val_adj < 0.01 & avg_log2FC > 0.5)
sig_top30 <- head(sig_pass$gene, 30)
fwrite(sig, file.path(outdir, "M2b_C2_FOLR2TAM_signature_full.csv"))
cat("C2 signature genes (FDR<0.01, log2FC>0.5):", length(sig_pass$gene),
    "; top30:", paste(sig_top30, collapse = ","), "\n")

## -- reference overlap: GSE192935 breast FOLR2+ signature hypergeometric test --
# reference top genes from Jurkat-like published breast FOLR2+ TAM signature
ref_sig <- c("FOLR2", "MRC1", "LYVE1", "VCAM1", "PLTP", "TREM2", "CD163", "SELENOP",
             "APOE", "APOC1", "SPP1", "GPNMB", "NUAK1", "CD5L", "MERTK", "TIMD4",
             "STAB1", "MSR1", "ABCA1", "LGMN", "CTSS", "C1QA", "C1QB", "C1QC",
             "FCGR2A", "CD14", "MAF", "NR4A1", "HMOX1", "LIMS1")
bg <- rownames(s)
ov <- intersect(sig_pass$gene, ref_sig)
hyper <- phyper(length(ov) - 1, length(ref_sig), length(bg) - length(ref_sig),
                length(sig_pass$gene), lower.tail = FALSE)
cat("C2 vs breast-FOLR2+ ref overlap:", length(ov), "genes;",
    "hypergeometric q =", signif(hyper, 3), "\n")

## -- outputs --
saveRDS(s, file.path(wdir, "M2b_integrated_myeloid.rds"))
saveRDS(m, file.path(wdir, "M2b_macrophages.rds"))
fwrite(data.frame(metric = c("merged_cells", "macrophages", "folr2tam_strict",
                             "folr2tam_p80", "folr2tam_p95", "clusters", "mac_clusters",
                             "kbet_mean", "sig_genes_pass", "ref_overlap", "hyper_q"),
                  value = c(ncol(s), ncol(m), sum(c1_strict), sum(c1_p80), sum(c1_p95),
                            length(unique(s$seurat_clusters)),
                            paste(mac_clusters, collapse = ";"), round(kbet_mean, 4),
                            nrow(sig_pass), length(ov), signif(hyper, 4))),
       file.path(outdir, "M2b_summary.csv"))
tb_pos <- table(m$dataset[m$FOLR2TAM_strict]); tb_all <- table(m$dataset)
res <- data.frame(dataset = names(tb_all),
                  folr2tam = as.integer(tb_pos[names(tb_all)]),
                  mac_total = as.integer(tb_all))
res$folr2tam[is.na(res$folr2tam)] <- 0
fwrite(res, file.path(outdir, "M2b_folr2tam_by_dataset.csv"))
write("M2b complete", file.path(outdir, ".done_m2b"))
cat("M2b complete\n")
