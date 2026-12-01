# M2a_run.R — per-dataset loading, per-sample QC + doublet detection, myeloid extraction
# Per preregistration C1 + pipeline_specification M2; seed 20261122
suppressMessages({
  library(Seurat); library(scDblFinder); library(data.table); library(Matrix)
})
set.seed(20261122)
base  <- "/mnt/results/experiment"
ddir  <- file.path(base, "01_data/scrna")
outdir <- file.path(base, "03_outputs/M2_scrna")
wdir  <- "/workspace/M2_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

# Per-sample QC + doublet detection; counts = genes x cells sparse; sample = named vector
qc_by_sample <- function(counts, dataset, sample_vec, anno = NULL) {
  samples <- unique(sample_vec)
  keep_cols <- character(); pre <- qc1 <- qc2 <- 0
  for (sm in samples) {
    cols <- which(sample_vec == sm)
    pre <- pre + length(cols)
    sub <- counts[, cols, drop = FALSE]
    s <- CreateSeuratObject(counts = sub, project = dataset, min.cells = 3)
    if (ncol(s) < 10) next
    s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")
    s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
    qc1 <- qc1 + ncol(s)
    if (ncol(s) < 10) next
    sce <- as.SingleCellExperiment(s)   # counts input; CellBender skipped (Deviations)
    sce <- scDblFinder(sce)
    ok <- as.character(sce$scDblFinder.class) == "singlet"
    qc2 <- qc2 + sum(ok)
    keep_cols <- c(keep_cols, colnames(s)[ok])
    rm(s, sce, sub); invisible(gc())
  }
  counts <- counts[, keep_cols, drop = FALSE]
  if (!is.null(anno)) {
    common <- intersect(colnames(counts), rownames(anno))
    counts <- counts[, common, drop = FALSE]
  }
  list(counts = counts,
       stats = data.frame(dataset = dataset, cells_pre_qc = pre,
                          cells_post_qc = qc1, cells_post_dbl = qc2))
}

myeloid_keep <- function(s) {
  ann <- NULL
  for (cn in c("Cell_type", "clTopLevel", "Global_Cluster")) {
    if (cn %in% names(s@meta.data)) ann <- as.character(s@meta.data[[cn]])
  }
  sel <- rep(FALSE, ncol(s))
  if (!is.null(ann)) sel <- grepl("^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|CD14|CD16|KC|Neu|prolif",
                                  ann, ignore.case = TRUE)
  src <- "provided"
  if (sum(sel) < 100) {                     # marker-based fallback
    g <- list(mac = c("LYZ", "S100A8", "S100A9", "CD68", "CD14", "FCN1", "C1QA",
                      "C1QB", "LST1", "TYROBP", "AIF1", "MSR1"),
              epi = c("EPCAM", "KRT8", "KRT18", "KRT19", "MUC2", "CEACAM5"),
              lym = c("CD3D", "CD3E", "MS4A1", "NKG7", "CD8A", "IL7R"))
    g <- lapply(g, function(x) intersect(x, rownames(s)))
    sc <- sapply(g, function(x) colMeans(LayerData(s, layer = "counts")[x, , drop = FALSE]))
    sel <- sc[, "mac"] > pmax(sc[, "epi"], sc[, "lym"]) & sc[, "mac"] > 0.5
    src <- "marker"
  }
  list(cells = colnames(s)[sel], source = src, n = sum(sel))
}

process_dataset <- function(counts, dataset, sample_vec, anno = NULL) {
  rdsf <- file.path(wdir, paste0("myeloid_", dataset, ".rds"))
  stf <- file.path(wdir, paste0("stats_", dataset, ".rds"))
  if (file.exists(rdsf)) {                 # skip already-processed datasets
    st <- if (file.exists(stf)) readRDS(stf) else {
      s_old <- readRDS(rdsf)
      data.frame(dataset = dataset, cells_pre_qc = NA, cells_post_qc = NA,
                 cells_post_dbl = NA, myeloid_cells = ncol(s_old),
                 myeloid_source = NA)
    }
    cat("skip", dataset, "- already processed\n")
    return(st)
  }
  q <- qc_by_sample(counts, dataset, sample_vec, anno)
  s <- CreateSeuratObject(counts = q$counts, project = dataset, min.cells = 3)
  s$dataset <- dataset
  s$sample_id <- sample_vec[colnames(s)]
  if (!is.null(anno)) {
    md <- anno[colnames(s), , drop = FALSE]
    for (cn in colnames(md)) s[[cn]] <- md[[cn]]
  }
  mk <- myeloid_keep(s)
  s_m <- subset(s, cells = mk$cells)
  st <- q$stats
  st$myeloid_cells <- ncol(s_m); st$myeloid_source <- mk$source
  saveRDS(s_m, rdsf)
  saveRDS(st, stf)
  rm(s, s_m); invisible(gc())
  st
}

# Chunked TSV reader: genes x cells TSV with n_lead leading columns; returns
# cells x genes sparse without ever materialising the full dense matrix
read_tsv_sparse <- function(path, n_lead = 1, sep = "\t", quote = "\"") {
  hdr <- names(fread(path, nrows = 0, header = TRUE, sep = sep, quote = quote))
  lead <- hdr[seq_len(n_lead)]
  cell_cols <- hdr[-seq_len(n_lead)]
  chunks <- split(cell_cols, ceiling(seq_along(cell_cols) / 2000))
  mats <- lapply(chunks, function(cc) {
    d <- fread(path, select = c(lead, cc), header = TRUE, sep = sep, quote = quote)
    lv <- as.data.frame(d[, seq_len(n_lead), with = FALSE])
    m <- Matrix(t(as.matrix(d[, -(1:n_lead), with = FALSE])), sparse = TRUE)
    dimnames(m) <- if (n_lead == 1) list(cc, lv[[1]]) else list(lv[[2]], lv[[1]])
    m
  })
  out <- do.call(rbind, mats)                 # cells x genes
  out <- t(out)                               # genes x cells
  list(counts = out, genes = rownames(out), cells = colnames(out))
}

summary_rows <- list()

## -- GSE178341 (Pelka 2021): myeloid = clTopLevel; per-sample QC after full read --
cat("== GSE178341 ==\n")
clu <- read.csv(gzfile(file.path(ddir, "GSE178341_cluster.csv.gz")), check.names = FALSE)
metat <- read.csv(gzfile(file.path(ddir, "GSE178341_metatables.csv.gz")), check.names = FALSE)
# barcodes verified unique across all 370k cellIDs; cellID = <batchID>_id-<barcode>
b2cell <- setNames(clu$sampleID, sub(".*-id-", "", clu$sampleID))
b2sample <- setNames(clu$batchID, sub(".*-id-", "", clu$sampleID))
b2top <- setNames(clu$clTopLevel, sub(".*-id-", "", clu$sampleID))
b2mid <- setNames(clu$clMidwayPr, sub(".*-id-", "", clu$sampleID))
counts <- Read10X_h5(file.path(ddir, "GSE178341_crc10x_full_c295v4_submit.h5"))
if (is.list(counts)) counts <- counts$`Gene Expression`
cellIDs <- unname(b2cell[colnames(counts)])
keepb <- !is.na(cellIDs)
counts <- counts[, keepb]
sv <- unname(b2sample[colnames(counts)])
anno <- data.frame(clTopLevel = unname(b2top[colnames(counts)]),
                   clMidwayPr = unname(b2mid[colnames(counts)]),
                   row.names = colnames(counts))
cat("mapped cells:", ncol(counts), "of", length(keepb), "\n")
summary_rows[["GSE178341"]] <- process_dataset(counts, "GSE178341", sv, anno = anno)
rm(counts, clu, metat); invisible(gc())

## -- GSE132465 (Lee 2020 SMC; raw UMI, genes x cells TSV, chunked) --
cat("== GSE132465 ==\n")
rd <- read_tsv_sparse(file.path(ddir, "GSE132465_raw_UMI.txt.gz"), n_lead = 1)
counts <- rd$counts; genes <- rd$genes; cells <- rd$cells
sv <- sub("_.*", "", cells)
anno <- read.delim(gzfile(file.path(ddir, "GSE132465_cell_annotation.txt.gz")),
                   stringsAsFactors = FALSE, row.names = 1)
summary_rows[["GSE132465"]] <- process_dataset(counts, "GSE132465", sv, anno = anno)
rm(rd, counts, anno); invisible(gc())

## -- GSE144735 (Lee 2020 KUL3; same format) --
cat("== GSE144735 ==\n")
rd <- read_tsv_sparse(file.path(ddir, "GSE144735_raw_UMI.txt.gz"), n_lead = 1)
counts <- rd$counts; genes <- rd$genes; cells <- rd$cells
sv <- sub("_.*", "", cells)
anno <- read.delim(gzfile(file.path(ddir, "GSE144735_annotation.txt.gz")),
                   stringsAsFactors = FALSE, row.names = 1)
summary_rows[["GSE144735"]] <- process_dataset(counts, "GSE144735", sv, anno = anno)
rm(rd, counts, anno); invisible(gc())

## -- GSE146771 (Zhang 2020; TPM only -> provided QC filters, no scDblFinder) --
cat("== GSE146771 ==\n")
read_tpm_space <- function(path) {
  hdr_row <- fread(path, nrows = 1, header = FALSE, sep = " ", quote = "\"")
  cells <- as.character(unlist(hdr_row[1, -1]))  # first field = corner cell
  n <- length(cells)
  chunks <- split(seq_len(n), ceiling(seq_len(n) / 2000))
  mats <- lapply(chunks, function(idx) {
    d <- fread(path, header = FALSE, sep = " ", quote = "\"", select = c(1L, idx + 1L))
    genes <- as.character(d[[1]])
    m <- Matrix(t(as.matrix(d[, -1, with = FALSE])), sparse = TRUE)
    dimnames(m) <- list(cells[idx], genes)
    m
  })
  out <- t(do.call(rbind, mats))  # genes x cells
  list(counts = out, genes = rownames(out), cells = colnames(out))
}
rd <- read_tpm_space(file.path(ddir, "GSE146771_10x_TPM.txt.gz"))
tpmM <- rd$counts  # genes x cells, dimnames already set
md <- read.delim(gzfile(file.path(ddir, "GSE146771_10x_Metadata.txt.gz")),
                 stringsAsFactors = FALSE)
rownames(md) <- md$CellName  # TPM列名 = CellName
common <- intersect(rownames(md), colnames(tpmM))
md <- md[common, ]; tpmM <- tpmM[, common]
s <- CreateSeuratObject(counts = tpmM, project = "GSE146771")
s$dataset <- "GSE146771"; s$TPM_based <- TRUE
for (cn in c("Sample", "Tissue", "Platform", "Global_Cluster", "Sub_Cluster")) {
  if (cn %in% colnames(md)) s[[cn]] <- md[[cn]]
}
mk <- myeloid_keep(s)
s_m <- subset(s, cells = mk$cells)
summary_rows[["GSE146771"]] <- data.frame(dataset = "GSE146771",
  cells_pre_qc = nrow(md), cells_post_qc = sum(md$filter.nUMI > 0),
  cells_post_dbl = NA, myeloid_cells = ncol(s_m), myeloid_source = mk$source)
saveRDS(s_m, file.path(wdir, "myeloid_GSE146771.rds"))
rm(tpmM, md, s, s_m); invisible(gc())

## -- GSE231559 & GSE245552 (per-sample 10x triplets; STREAMING to bound memory) --
for (ds in c("GSE231559", "GSE245552")) {
  cat("==", ds, "==\n")
  rdsf <- file.path(wdir, paste0("myeloid_", ds, ".rds"))
  stf <- file.path(wdir, paste0("stats_", ds, ".rds"))
  if (file.exists(rdsf)) {
    st <- if (file.exists(stf)) readRDS(stf) else
      data.frame(dataset = ds, cells_pre_qc = NA, cells_post_qc = NA,
                 cells_post_dbl = NA, myeloid_cells = NA, myeloid_source = NA)
    summary_rows[[ds]] <- st; cat("skip", ds, "- already processed\n"); next
  }
  gsm_samples <- sort(unique(sub("_(barcodes|features|matrix)\\..*$", "",
                                 list.files(file.path(ddir, ds)))))
  sing <- list(); pre <- qc1 <- qc2 <- 0
  for (gs in gsm_samples) {
    samp <- sub("^GSM[0-9]+_", "", gs)
    f <- file.path(ddir, ds, gs)
    bc <- read.delim(paste0(f, "_barcodes.tsv.gz"), header = FALSE)[[1]]
    ft <- read.delim(paste0(f, "_features.tsv.gz"), header = FALSE)
    m <- readMM(paste0(f, "_matrix.mtx.gz"))
    rownames(m) <- make.unique(ft$V2)
    colnames(m) <- paste0(samp, "_", bc)
    pre <- pre + ncol(m)
    s <- CreateSeuratObject(counts = m, project = samp, min.cells = 3)
    rm(m); invisible(gc())
    if (ncol(s) < 10) next
    s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")
    s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
    qc1 <- qc1 + ncol(s)
    if (ncol(s) < 10) next
    sce <- as.SingleCellExperiment(s)
    sce <- scDblFinder(sce)
    ok <- as.character(sce$scDblFinder.class) == "singlet"
    qc2 <- qc2 + sum(ok)
    sing[[samp]] <- LayerData(s, layer = "counts")[, colnames(s)[ok]]
    rm(s, sce); invisible(gc())
    cat("  ", samp, "done\n")
  }
  allg <- Reduce(union, lapply(sing, rownames))  # 对齐各样本基因行
  sing <- lapply(sing, function(m) {
    if (identical(rownames(m), allg)) return(m)
    mm <- Matrix(0, nrow = length(allg), ncol = ncol(m),
                 dimnames = list(allg, colnames(m)), sparse = TRUE)
    mm[rownames(m), ] <- m
    mm
  })
  counts <- do.call(cbind, sing)          # filtered singlet counts, genes x cells
  rm(sing); invisible(gc())
  sv2 <- sub("_.*", "", colnames(counts))
  anno <- data.frame(sample = sv2, row.names = colnames(counts))
  s <- CreateSeuratObject(counts = counts, project = ds, min.cells = 3)
  rm(counts); invisible(gc())
  s$dataset <- ds; s$sample_id <- sv2[colnames(s)]
  for (cn in colnames(anno)) s[[cn]] <- anno[[cn]]
  mk <- myeloid_keep(s)
  s_m <- subset(s, cells = mk$cells)
  st <- data.frame(dataset = ds, cells_pre_qc = pre, cells_post_qc = qc1,
                   cells_post_dbl = qc2, myeloid_cells = ncol(s_m),
                   myeloid_source = mk$source)
  saveRDS(s_m, rdsf); saveRDS(st, stf)
  summary_rows[[ds]] <- st
  rm(s, s_m); invisible(gc())
}

## -- GSE192935 (semicolon CSV; counts genes x cells) --
cat("== GSE192935 ==\n")
rd <- read_tsv_sparse(file.path(ddir, "GSE192935_RawCounts_HumanSC.csv.gz"),
                      n_lead = 1, sep = ";")
counts <- rd$counts                              # genes x cells
rownames(counts) <- make.unique(rownames(counts))
anno_cells <- colnames(counts)
md <- read.csv(gzfile(file.path(ddir, "GSE192935_Metadata_HumanSC.csv.gz")),
               sep = ";", check.names = FALSE, row.names = 1)
md$cellkey <- make.unique(rownames(md))
sv <- md$orig.ident[match(anno_cells, md$cellkey)]
sv[is.na(sv)] <- "unknown"
anno <- md[match(anno_cells, md$cellkey), , drop = FALSE]
anno$cellkey <- NULL
summary_rows[["GSE192935"]] <- process_dataset(counts, "GSE192935", sv, anno = anno)
rm(rd, counts, md); invisible(gc())

## -- summary --
sumdf <- do.call(rbind, summary_rows)
write.csv(sumdf, file.path(outdir, "M2a_qc_summary.csv"), row.names = FALSE)
write("M2a complete", file.path(outdir, ".done_m2a"))
cat("M2a complete\n"); print(sumdf)
