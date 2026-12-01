# M5c_checkpoint_pairs.R — 聚焦免疫检查点配对的置换p值（复用M5c checkpoint）
suppressMessages({library(data.table); library(Matrix)})
set.seed(20261122)
base <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M5_mechanism")
mats <- readRDS("/workspace/M5_objects/M5c_expr_matrix.rds")
e <- mats$e
load(file.path(base, "01_data/scrna/CellChatDB.human.rda"))
cx <- CellChatDB.human$complex
rec_units <- function(r) if (r %in% rownames(cx)) unique(unlist(strsplit(paste(cx[r, grep("^subunit", colnames(cx))]), ";"))) else r
pairs <- data.table(ligand = c("LGALS9","NECTIN2","PVR","PDCD1LG2","CD274","LGALS9","CCL18","CXCL12"),
                    receptor = c("HAVCR2","TIGIT","TIGIT","PDCD1","PDCD1","PTPRC","CCR4","CXCR4"))
pool_src <- c(mats$c1, mats$other); pool_tgt <- c(mats$t, mats$fib)
nperm <- 2000
res <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
  lg <- pairs$ligand[k]; ru <- rec_units(pairs$receptor[k]); ru <- ru[ru %in% rownames(e)]
  if (!lg %in% rownames(e) || length(ru) == 0) return(NULL)
  # 受体亚基取T细胞中表达最高者
  ru_use <- ru[which.max(vapply(ru, function(rr) mean(e[rr, mats$t]), 0))]
  v_lig <- e[lg, pool_src]; v_rec <- e[ru_use, pool_tgt]   # 保留命名（按细胞名索引）
  mean_rec_obs <- mean(v_rec[mats$t])       # 靶组固定为实际T细胞
  obs <- sqrt(mean(v_lig[mats$c1]) * mean_rec_obs)
  obs_other <- sqrt(mean(v_lig[mats$other]) * mean_rec_obs)
  perm <- replicate(nperm, {
    i_s <- sample.int(length(pool_src), length(mats$c1))   # 仅打乱巨噬源组
    sqrt(mean(v_lig[i_s]) * mean_rec_obs)
  })
  data.frame(ligand = lg, receptor = ru_use, score_FOLR2p = round(obs, 4),
             score_otherMac = round(obs_other, 4),
             fold_enrich = round(obs / max(obs_other, 1e-6), 2),
             p_perm = (sum(perm >= obs) + 1) / (nperm + 1))
}))
print(res)
p_out <- file.path(outdir, "M5c_checkpoint_pairs_pval.csv")
if (file.exists(p_out)) unlink(p_out)
fwrite(res, p_out, row.names = FALSE)
cat("done\n")
