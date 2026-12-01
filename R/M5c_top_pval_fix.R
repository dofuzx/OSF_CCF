# M5c_top_pval_fix.R — 用修正置换（源组打乱、靶组固定）重算M5c主表p值
suppressMessages({library(data.table); library(Matrix)})
set.seed(20261122)
base <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M5_mechanism")
mats <- readRDS("/workspace/M5_objects/M5c_expr_matrix.rds")
e <- mats$e
load(file.path(base, "01_data/scrna/CellChatDB.human.rda"))
cx <- CellChatDB.human$complex
rec_units <- function(r) if (r %in% rownames(cx)) unique(unlist(strsplit(paste(cx[r, grep("^subunit", colnames(cx))]), ";"))) else r
top <- fread(file.path(outdir, "M5c_LR_pairs_top.csv"))
pool_src <- c(mats$c1, mats$other)
nperm <- 2000
top[, p_perm_fixed := NA_real_]
for (k in seq_len(nrow(top))) {
  lg <- top$ligand[k]; ru <- rec_units(top$receptor[k]); ru <- ru[ru %in% rownames(e)]
  tgt_cells <- if (top$target[k] == "T_cell") mats$t else mats$fib
  if (!lg %in% rownames(e) || length(ru) == 0) next
  ru_use <- ru[which.max(vapply(ru, function(rr) mean(e[rr, tgt_cells]), 0))]
  v_lig <- e[lg, pool_src]
  mean_rec_obs <- mean(e[ru_use, tgt_cells])
  obs <- top$score[k]
  perm <- replicate(nperm, sqrt(mean(v_lig[sample.int(length(pool_src), length(mats$c1))]) * mean_rec_obs))
  top$p_perm_fixed[k] <- (sum(perm >= obs) + 1) / (nperm + 1)
}
setorder(top, source, target, p_perm_fixed, -score)
fwrite(top, file.path(outdir, "M5c_LR_pairs_top_pvalfix.csv"), row.names = FALSE)
print(top[, head(.SD, 12), by = .(source, target)])
cat("done\n")
