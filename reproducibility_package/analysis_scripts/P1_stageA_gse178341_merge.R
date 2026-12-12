#!/usr/bin/env Rscript
# =============================================================================
# P1_stageA_gse178341_merge.R —— 合并分片产出的 GSE178341 髓系细胞
#
# 输入：P1_stageA_gse178341_dbl.R 各分片写出的
#       parts_gse178341/<batchID>.rds   （该 batch 的髓系细胞 counts，全基因空间）
#       parts_gse178341/_stats_*.csv
# 输出：objects/myeloid_GSE178341.rds   （Seurat 对象，归档 process_dataset 结构）
#       objects/stats_GSE178341.rds / .csv
#
# 归档对应：M2a_run.R process_dataset()
#   q$counts（singlets，全基因空间）
#     -> CreateSeuratObject(counts = q$counts, project = dataset, min.cells = 3)
#     -> s$dataset / s$sample_id / anno 列
#     -> myeloid_keep(s)  →  subset(s, cells = mk$cells)
# 本脚本的髓系筛选已在分片阶段按 clTopLevel 正则完成（等价于归档 provided 路径），
# 因此这里只做合并 + 数据集级 min.cells=3 + 元数据装配。
#
# 用法: Rscript P1_stageA_gse178341_merge.R [OUTDIR]
# =============================================================================
suppressMessages({library(Seurat); library(Matrix)})

args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1) args[1] else
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
PARTDIR <- file.path(OUTDIR, "parts_gse178341")
OBJDIR  <- file.path(OUTDIR, "objects")
dir.create(OBJDIR, recursive = TRUE, showWarnings = FALSE)

lg <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = ""); flush.console() }

CLU <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna/GSE178341_cluster.csv.gz"
clu <- read.csv(gzfile(CLU), check.names = FALSE)
b2top   <- setNames(as.character(clu$clTopLevel), as.character(clu$sampleID))
b2batch <- setNames(as.character(clu$batchID), as.character(clu$sampleID))
rm(clu); invisible(gc())

parts <- sort(list.files(PARTDIR, pattern = "\\.rds$"))
if (!length(parts)) stop("没有可合并的 part：", PARTDIR)
lg("part 数 = ", length(parts))

pieces <- list()
for (p in parts) {
  bi <- sub("\\.rds$", "", p)
  m <- readRDS(file.path(PARTDIR, p))
  pieces[[bi]] <- m
  rm(m); invisible(gc())
}
cnt <- do.call(cbind, pieces); rm(pieces); invisible(gc())
lg("合并髓系矩阵 ", paste(dim(cnt), collapse = "x"), "  nnz ",
   format(length(cnt@x), big.mark = ","))

## 归档：数据集级 CreateSeuratObject(min.cells=3)
gcount <- tabulate(cnt@i + 1L, nbins = nrow(cnt))
keep_g <- which(gcount >= 3)
if (length(keep_g) < nrow(cnt)) {
  lg("数据集级 min.cells=3: ", nrow(cnt), " -> ", length(keep_g), " 基因")
  cnt <- cnt[keep_g, , drop = FALSE]
}

cells <- colnames(cnt)
s <- Seurat::CreateSeuratObject(counts = cnt, project = "GSE178341", min.cells = 0)
rm(cnt); invisible(gc())
s$dataset    <- "GSE178341"
s$sample_id  <- factor(unname(b2batch[cells]))
s$clTopLevel <- unname(b2top[cells])
lg("Seurat 对象: ", ncol(s), " 细胞 x ", nrow(s), " 基因")

old <- file.path(OBJDIR, "myeloid_GSE178341.rds")
if (file.exists(old) && !file.exists(file.path(OBJDIR, "myeloid_GSE178341_prev.rds"))) {
  file.copy(old, file.path(OBJDIR, "myeloid_GSE178341_prev.rds"))
  lg("旧版本已备份为 myeloid_GSE178341_prev.rds")
}
saveRDS(s, file.path(OBJDIR, "myeloid_GSE178341.rds"))

## 统计汇总
stf <- sort(list.files(PARTDIR, pattern = "^_stats_.*\\.csv$"))
st <- do.call(rbind, lapply(stf, function(f) read.csv(file.path(PARTDIR, f),
                                                       stringsAsFactors = FALSE)))
st <- st[!duplicated(st$batchID), ]
st <- st[order(st$batchID), ]

## ⚠️ stats 的 n_pre 是 **h5 内的细胞数 = QC 之后**（252,726），
##    归档口径的 cells_pre_qc(370,115) 必须取自 Python 端 manifest 的 n_pre。
man <- read.csv(file.path(OUTDIR, "GSE178341_batches", "manifest.csv"),
                stringsAsFactors = FALSE)
cells_pre_qc <- sum(as.integer(man$n_pre), na.rm = TRUE)

stats <- data.frame(dataset = "GSE178341",
                    cells_pre_qc = cells_pre_qc,
                    cells_post_qc = sum(st$n_post_qc, na.rm = TRUE),
                    cells_post_dbl = sum(st$n_singlet, na.rm = TRUE),
                    myeloid_cells = ncol(s),
                    myeloid_source = "provided",
                    stringsAsFactors = FALSE)
if (nrow(st) != 180L) lg("⚠️ 批次统计行数 = ", nrow(st), "（应为 180）")
saveRDS(stats, file.path(OBJDIR, "stats_GSE178341.rds"))
write.csv(stats, file.path(OBJDIR, "stats_GSE178341.csv"), row.names = FALSE)
write.csv(st, file.path(OBJDIR, "GSE178341_batch_stats.csv"), row.names = FALSE)

lg("=== GSE178341 合并完成 ===")
print(stats)
lg("归档基线: pre=370115 post_qc=252726 post_dbl=242423 myeloid=35374")
cat(jsonlite::toJSON(list(
  dataset = "GSE178341",
  cells_pre_qc = stats$cells_pre_qc, cells_post_qc = stats$cells_post_qc,
  cells_post_dbl = stats$cells_post_dbl, myeloid_cells = stats$myeloid_cells,
  n_batches = nrow(st),
  archived = list(cells_pre_qc = 370115, cells_post_qc = 252726,
                  cells_post_dbl = 242423, myeloid_cells = 35374),
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
), auto_unbox = TRUE, pretty = TRUE))
