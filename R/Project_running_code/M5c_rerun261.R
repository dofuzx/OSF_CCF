# M5c_rerun261.R — 用verified 261完整重跑M5c LR打分+置换检验
# 方法与M5c_run.R/M5c_top_pval_fix.R逐行一致，仅C1/other标签替换为锁定判据重算值
suppressMessages({library(Seurat); library(data.table); library(Matrix)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M7_robustness")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

mats <- readRDS("/workspace/M5_objects/M5c_expr_matrix.rds")
e <- mats$e

## verified 261（M7c锁定判据重算）
m <- readRDS("/workspace/M2_objects/M2b_macrophages.rds")
cm <- GetAssayData(m, assay="RNA", layer="data")
g_pos <- intersect(c("MRC1","VCAM1","LYVE1","PLTP"), rownames(cm))
g_low <- intersect(c("S100A8","S100A9","FCN1"), rownames(cm))
folr2 <- cm["FOLR2",]
pos2 <- colSums(cm[g_pos,,drop=FALSE] > 0)
q80 <- sapply(g_low, function(gn) quantile(cm[gn,], 0.8))
low80 <- colMeans(t(t(cm[g_low,]) < q80))
q90 <- quantile(folr2, 0.9)
sr <- folr2 > q90 & pos2 >= 2 & low80 < 1
md <- m@meta.data
ver_bc <- sub("^GSE178341_", "", colnames(m)[md$dataset=="GSE178341" & sr])
c1_new <- intersect(ver_bc, colnames(e))
# other：从e中剩余GSE178341巨噬抽15,000
mac_pool_e <- intersect(union(mats$c1, mats$other), colnames(e))
other_new <- sample(setdiff(mac_pool_e, c1_new), 15000)
cat("c1_new:", length(c1_new), "other_new:", length(other_new), "\n")

gm <- sapply(list(FOLR2p_TAM=c1_new, Mac_other=other_new,
                  T_cell=mats$t, Fibroblast=mats$fib),
             function(g) rowMeans(e[, g, drop=FALSE]))

## 与M5c_run.R一致的全对打分
load(file.path(base, "01_data/scrna/CellChatDB.human.rda"))
db <- CellChatDB.human$interaction
cx <- CellChatDB.human$complex
rec_units <- function(r) {
  if (r %in% rownames(cx)) {
    u <- unique(unlist(strsplit(paste(cx[r, grep("^subunit", colnames(cx))]), ";")))
    u[u != "NA" & u != ""]
  } else r
}
score_pair <- function(lig, recs, src, tgt) {
  l <- if (lig %in% rownames(gm)) gm[lig, src] else 0
  r <- max(vapply(recs, function(rr) if (rr %in% rownames(gm)) gm[rr, tgt] else 0, 0))
  if (l == 0 || r == 0) 0 else sqrt(l * r)
}
res <- rbindlist(lapply(c("FOLR2p_TAM", "Mac_other"), function(src) {
  rbindlist(lapply(c("T_cell", "Fibroblast"), function(tgt) {
    rbindlist(lapply(seq_len(nrow(db)), function(i) {
      s <- score_pair(db$ligand[i], rec_units(db$receptor[i]), src, tgt)
      if (s > 0) data.frame(source=src, target=tgt, ligand=db$ligand[i],
                            receptor=db$receptor[i], pathway=db$pathway_name[i],
                            score=round(s,4)) else NULL
    }))
  }))
}))
cat("scored pairs:", nrow(res), "\n")
res <- res[, .SD[order(-score)], by=.(source, target)]
fwrite(res, file.path(outdir, "M5c_rerun261_LR_pairs_all.csv"))

## 置换（pvalfix方案：源组在巨噬池内打乱、靶组固定），n=2000
pool_src <- c(c1_new, other_new)
nperm <- 2000
top <- res[source=="FOLR2p_TAM", head(.SD, 30), by=.(target)]
top[, p_perm := NA_real_]
for (k in seq_len(nrow(top))) {
  ru <- rec_units(top$receptor[k]); ru <- ru[ru %in% rownames(e)]
  lg <- top$ligand[k]; lg <- lg[lg %in% rownames(e)]
  if (length(lg)==0 || length(ru)==0) next
  ru_use <- ru[which.max(vapply(ru, function(rr) gm[rr, top$target[k]], 0))]
  v_lig <- as.numeric(e[lg, pool_src])
  obs <- top$score[k]
  obs_other <- sqrt(gm[lg, "Mac_other"] * gm[ru_use, top$target[k]])
  perm <- vapply(seq_len(nperm), function(p) {
    i_s <- sample.int(length(pool_src), length(c1_new))
    sqrt(mean(v_lig[i_s]) * gm[ru_use, top$target[k]])
  }, 0)
  top$p_perm[k] <- (sum(perm >= obs) + 1) / (nperm + 1)
  top$fold_other[k] <- round(obs / max(obs_other, 1e-6), 2)
}
setorder(top, target, p_perm, -score)
fwrite(top, file.path(outdir, "M5c_rerun261_LR_pairs_top.csv"))

## 检查点配对（免疫检查点8对，与M5c_checkpoint_pairs.R同列表）
pairs <- data.table(ligand=c("LGALS9","NECTIN2","PVR","PDCD1LG2","CD274","LGALS9","CCL18","CXCL12"),
                    receptor=c("HAVCR2","TIGIT","TIGIT","PDCD1","PDCD1","PTPRC","CCR4","CXCR4"))
pool_tgt <- c(mats$t, mats$fib)
cp <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
  lg <- pairs$ligand[k]; ru <- rec_units(pairs$receptor[k]); ru <- ru[ru %in% rownames(e)]
  if (!lg %in% rownames(e) || length(ru)==0) return(NULL)
  ru_use <- ru[which.max(vapply(ru, function(rr) mean(e[rr, mats$t]), 0))]
  v_lig <- e[lg, pool_src]; v_rec <- e[ru_use, pool_tgt]
  mean_rec_obs <- mean(v_rec[mats$t])
  obs <- sqrt(mean(v_lig[c1_new]) * mean_rec_obs)
  obs_other <- sqrt(mean(v_lig[other_new]) * mean_rec_obs)
  perm <- replicate(nperm, {
    i_s <- sample.int(length(pool_src), length(c1_new))
    sqrt(mean(v_lig[i_s]) * mean_rec_obs)
  })
  data.frame(ligand=lg, receptor=ru_use, score_FOLR2p=round(obs,4),
             score_otherMac=round(obs_other,4),
             fold_enrich=round(obs/max(obs_other,1e-6),2),
             p_perm=(sum(perm>=obs)+1)/(nperm+1))
}))
fwrite(cp, file.path(outdir, "M5c_rerun261_checkpoint_pairs.csv"))
print(cp)
cat("rerun261 done\n")
