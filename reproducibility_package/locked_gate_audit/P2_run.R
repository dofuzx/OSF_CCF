## P2 — 518 vs 261 cell-label version audit chain
suppressMessages({library(Seurat); library(data.table); library(Matrix)})
set.seed(20261122)
wdir   <- "/workspace/p8run"
outdir <- "/mnt/results/experiment/05_supplementrun/P2"
.libPaths(c("/workspace/Rlib", "/opt/conda/lib/R/library", .libPaths()))

mats <- readRDS("/mnt/shared-workspace/M5_objects/M5c_expr_matrix.rds")
e <- mats$e
s <- readRDS(file.path(wdir, "M2b_integrated_myeloid.rds"))

## ---- version A: verified 261 (locked strict rule on 52,253 macrophage domain) ----
md <- s@meta.data
mac_i <- which(md$cell_class == "Macrophage" & s$dataset == "GSE178341")
cm_all <- GetAssayData(s, assay = "RNA", layer = "data")
cm_mac <- cm_all[, mac_i]
g_pos <- intersect(c("MRC1","VCAM1","LYVE1","PLTP"), rownames(cm_mac))
g_low <- intersect(c("S100A8","S100A9","FCN1"), rownames(cm_mac))
folr2v <- cm_mac["FOLR2", ]
pos2 <- colSums(cm_mac[g_pos, , drop = FALSE] > 0)
q80 <- sapply(g_low, function(gn) quantile(cm_mac[gn, ], 0.8))
low80 <- colMeans(t(t(cm_mac[g_low, ]) < q80))
strictA <- folr2v > quantile(folr2v, 0.9) & pos2 >= 2 & low80 < 1
bc_261 <- sub("^GSE178341_", "", colnames(s)[mac_i][strictA])
cat("version A (261) re-derived:", length(bc_261), "\n")

## ---- version B: deprecated 518 (q90 on full myeloid, no low80 constraint) ----
gse_i <- which(s$dataset == "GSE178341")   # all myeloid cells of GSE178341
cm_g <- cm_all[, gse_i]
pos2_g <- colSums(cm_g[g_pos, , drop = FALSE] > 0)
q90_full <- quantile(cm_all["FOLR2", ], 0.9)   # background = all 112,210 myeloid
strictB <- cm_g["FOLR2", ] > q90_full & pos2_g >= 2
bc_518 <- sub("^GSE178341_", "", colnames(s)[gse_i][strictB])
cat("version B (518) re-derived:", length(bc_518), "\n")

## cross-check against archived labels
arch_518 <- intersect(mats$c1, unique(sub("^GSE178341_", "", colnames(e))))
ov_arch <- length(intersect(bc_518, arch_518))
cat("overlap with archived c1(518):", ov_arch, "of", length(arch_518), "\n")

## ---- set diff ----
a <- setdiff(bc_261, bc_518); b <- setdiff(bc_518, bc_261); o <- intersect(bc_261, bc_518)
diff_tab <- data.table(
  metric = c("n_versionA_strict261", "n_versionB_variant518", "overlap",
             "only_in_A", "only_in_B", "B_over_A_ratio"),
  value = c(length(bc_261), length(bc_518), length(o), length(a), length(b),
            round(length(bc_518) / length(bc_261), 3)))
fwrite(diff_tab, file.path(outdir, "P2_barcode_set_diff_summary.csv"))
dt <- rbindlist(list(
  data.table(barcode = o, in_A = TRUE, in_B = TRUE),
  data.table(barcode = a, in_A = TRUE, in_B = FALSE),
  data.table(barcode = b, in_A = FALSE, in_B = TRUE)))
fwrite(dt, file.path(outdir, "P2_barcode_diff_detail.csv"))
fwrite(data.table(barcode = bc_261), file.path(outdir, "P2_barcodes_versionA_261.csv"))
fwrite(data.table(barcode = bc_518), file.path(outdir, "P2_barcodes_versionB_518.csv"))

## ---- LR rerun with both label versions (2,000 perms, 3 checkpoint pairs) ----
load("/mnt/results/experiment/01_data/scrna/CellChatDB.human.rda")
db <- CellChatDB.human$interaction
cx <- CellChatDB.human$complex
rec_units <- function(r) {
  if (r %in% rownames(cx)) {
    u <- unique(unlist(strsplit(paste(cx[r, grep("^subunit", colnames(cx))]), ";")))
    u[u != "NA" & u != ""]
  } else r
}
run_lr <- function(c1_bc, tag) {
  c1_use <- intersect(c1_bc, colnames(e))
  other_use <- sample(setdiff(intersect(union(mats$c1, mats$other), colnames(e)), c1_use), 15000)
  gm <- sapply(list(FOLR2p_TAM = c1_use, Mac_other = other_use,
                    T_cell = mats$t, Fibroblast = mats$fib),
               function(g) rowMeans(e[, g, drop = FALSE]))
  pairs <- data.table(ligand = c("CXCL12", "PDCD1LG2", "CCL18"),
                      receptor = c("CXCR4", "PDCD1", "CCR4"))
  nperm <- 2000
  out <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
    lg <- pairs$ligand[k]; ru <- rec_units(pairs$receptor[k]); ru <- ru[ru %in% rownames(e)]
    if (!lg %in% rownames(e) || length(ru) == 0) return(NULL)
    ru_use <- ru[which.max(vapply(ru, function(rr) mean(e[rr, mats$t]), 0))]
    v_lig <- e[lg, union(c1_use, other_use)]
    rec_t <- mean(e[ru_use, mats$t])
    obs <- sqrt(mean(v_lig[c1_use]) * rec_t)
    obs_o <- sqrt(mean(v_lig[other_use]) * rec_t)
    perm <- replicate(nperm, {
      i_s <- sample.int(length(c1_use) + length(other_use), length(c1_use))
      sqrt(mean(v_lig[i_s]) * rec_t)
    })
    data.table(label_version = tag, ligand = lg, receptor = ru_use,
               score_FOLR2p = round(obs, 4), score_otherMac = round(obs_o, 4),
               fold_enrich = round(obs / max(obs_o, 1e-6), 2),
               p_perm = (sum(perm >= obs) + 1) / (nperm + 1))
  }))
  out
}
lr_261 <- run_lr(bc_261, "verified_261_locked")
lr_518 <- run_lr(bc_518, "deprecated_518_variant")
lr_all <- rbind(lr_261, lr_518)
fwrite(lr_all, file.path(outdir, "P2_LR_perm2000_518_vs_261.csv"))
print(lr_all)

## ---- gate code version archive (newly created git repo; no historical IDs exist) ----
repo <- file.path(wdir, "P2_gate_code_repo")
unlink(repo, recursive = TRUE); dir.create(repo, recursive = TRUE, showWarnings = FALSE)
file.copy("/mnt/results/experiment/00_protocol/M2_scrna_annotation.R",
          file.path(repo, "gate_code_locked_M2b_v261.R"), overwrite = TRUE)
writeLines(c(
  "# Deprecated 518 variant — derivation protocol (for audit only)",
  "# C1 labels as used in the original M5c run: FOLR2 > 90th percentile over the FULL",
  "# 112,210-cell myeloid background & >=2 of MRC1/VCAM1/LYVE1/PLTP positive;",
  "# the low80 (S100A8/S100A9/FCN1) constraint was NOT applied — this is the D7 deviation.",
  "# Reproduction script: P2_run.R in this repository."),
  file.path(repo, "gate_code_deprecated_M5c_v518_PROVENANCE.md"))
file.copy("/mnt/shared-workspace/p8run/P2_run.R", file.path(repo, "P2_run.R"),
          overwrite = TRUE)
gitc <- paste0("cd ", repo, " && git init -q && git add -A && git -c user.email=analysis@local ",
               "-c user.name=analysis commit -q -m ",
               "'P2 gate code version audit: locked 261 + deprecated 518'")
system(gitc)
commit_hash <- tryCatch(system(paste0("cd ", repo, " && git rev-parse HEAD"),
                               intern = TRUE), error = function(e) NA_character_)
## copy repo (incl. .git) into results and record checksums
repo_out <- file.path(outdir, "gate_code_repo")
unlink(repo_out, recursive = TRUE); dir.create(repo_out, recursive = TRUE)
system(paste0("cp -r ", repo, "/. ", repo_out, "/"))
system(paste0("cd ", repo, " && sha256sum *.R *.md > ", outdir, "/P2_sha256_checksums.txt"))
prov <- data.table(
  item = c("git_commit_hash", "git_repo", "zenodo_doi"),
  value = c(commit_hash, "05_supplementrun/P2/gate_code_repo",
            "pending user upload"))
fwrite(prov, file.path(outdir, "P2_provenance_ids.csv"))

## ---- THBS1 axis one-page reconciliation note ----
thbs <- c(
  "# THBS1 轴口径说明（一页版）",
  "",
  "**事件**：M5c 初版 LR 分析以 518 细胞标签（D7 偏离：全髓系 q90 背景、缺 low80 约束）",
  "报告 THBS1 配对显著；以 verified 261 锁定判据重跑后，THBS1 相关配对在检查点配对表中",
  "不再进入主结论引用列表。",
  "",
  "**口径规则（自 D7 起统一）**：所有正文引用的 LR 配对数字一律以 verified 261 标签、",
  "n=2,000 置换（源组在巨噬池内打乱、靶组固定）的重跑表为准；518 标签结果仅作为",
  "D7 审计材料保留（配体均值敏感性见 M7c_sensitivity_ligand_means.csv：THBS1 5.12x/4.76x）。",
  "",
  "**本次 P2 复核**：261 vs 518 双标签重跑 CXCL12-CXCR4、PDCD1LG2-PDCD1、CCL18-CCR4",
  "三个检查点配对（见 P2_LR_perm2000_518_vs_261.csv），结论稳健性以两版一致性表述。",
  "THBS1 不作为可引用显著轴；任何对 THBS1 的引用必须标注'deprecated 518 标签产物'。")
writeLines(thbs, file.path(outdir, "P2_THBS1_axis_onepager.md"))
cat("P2 done. 261:", length(bc_261), " 518:", length(bc_518),
    " overlap:", length(o), "\n")
