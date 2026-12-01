# M3a_run.R — TCGA-COAD/READ下载 → vst → WGCNA模块 → FOLR2+ TAM评分模块关联
# Per preregistration M3; seed 20261122. Checkpointed: counts与WGCNA结果分别缓存。
suppressMessages({
  library(TCGAbiolinks); library(DESeq2); library(GSVA); library(WGCNA)
  library(data.table); library(survival)
})
set.seed(20261122)
base    <- "/mnt/results/experiment"
outdir  <- file.path(base, "03_outputs/M3_wgcna")
wdir    <- "/workspace/M3_objects"
sdir    <- "/mnt/shared-workspace/M3_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)
dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
options(stringsAsFactors = FALSE)

## -- 1. TCGA counts (manual GDC API download; tar-based GDCdownload broken here) --
cntf <- file.path(wdir, "tcga_counts.rds")
if (file.exists(cntf)) {
  d <- readRDS(cntf); cat("loaded counts:", nrow(d$counts), "x", ncol(d$counts), "\n")
} else {
  q <- GDCquery(project = c("TCGA-COAD", "TCGA-READ"),
                data.category = "Transcriptome Profiling",
                data.type = "Gene Expression Quantification",
                workflow.type = "STAR - Counts",
                sample.type = "Primary Tumor")
  r <- getResults(q)
  map <- data.frame(file_id = r$file_id,
                    patient = substr(r$cases, 1, 12),
                    sample = r$cases)
  map <- map[grepl("-01A$", map$sample) | !grepl("-0[1-9][A-Z]$", map$sample), ]
  map <- map[order(map$patient, map$sample), ]
  map <- map[!duplicated(map$patient), ]      # one primary tumor per patient
  cat("files to fetch:", nrow(map), "\n")
  ddir <- "/workspace/GDCdata"; dir.create(ddir, showWarnings = FALSE)
  writeLines(map$file_id, file.path(wdir, "file_ids.txt"))
  cmd <- sprintf("cd %s && cat %s | xargs -P 8 -I{} sh -c 'test -s {}.tsv || curl -sf -o {}.tsv https://api.gdc.cancer.gov/data/{}'",
                 ddir, file.path(wdir, "file_ids.txt"))
  system(cmd)
  n_ok <- sum(file.size(file.path(ddir, paste0(map$file_id, ".tsv"))) > 10000,
              na.rm = TRUE)
  cat("downloaded OK:", n_ok, "of", nrow(map), "\n")
  stopifnot(n_ok == nrow(map))
  # read per-file unstranded counts (identical gene order across files)
  read1 <- function(fid) {
    x <- fread(file.path(ddir, paste0(fid, ".tsv")), sep = "\t", skip = 1,
               select = c("gene_id", "unstranded"))
    setnames(x, "unstranded", fid)
    x
  }
  g0 <- read1(map$file_id[1])$gene_id
  M <- matrix(0L, length(g0), nrow(map),
              dimnames = list(g0, as.character(map$patient)))
  for (i in seq_len(nrow(map))) {
    x <- read1(map$file_id[i])
    M[, i] <- x[[2]][match(g0, x$gene_id)]
  }
  cnt <- M[!grepl("^PAR_", rownames(M)), ]
  # ENSG -> symbol via Ensembl 104 GTF (GRCh38, same genome build as GDC)
  gtf <- "/workspace/Homo_sapiens.GRCh38.104.gtf.gz"
  if (!file.exists(gtf))
    download.file("https://ftp.ensembl.org/pub/release-104/gtf/homo_sapiens/Homo_sapiens.GRCh38.104.gtf.gz",
                  gtf)
  gt <- fread(cmd = paste("zcat", gtf, "| awk '$3==\"gene\"'"), header = FALSE,
              sep = "\t", select = c(9))
  attrv <- gt[[1]]
  ensg <- sub('.*gene_id "([^"]+)".*', "\\1", attrv)
  symb <- sub('.*gene_name "([^"]+)".*', "\\1", attrv)
  ann <- data.frame(ensg = sub("\\..*$", "", ensg), symbol = symb)
  ann <- ann[grepl("^ENSG", ann$ensg) & !grepl("gene_id", ann$symbol) &
               ann$symbol != "" & !duplicated(ann$ensg), ]
  rown <- sub("\\..*$", "", rownames(cnt))
  okr <- rown %in% ann$ensg & rown != ""
  cnt <- cnt[okr, ]
  symv <- ann$symbol[match(rown[okr], ann$ensg)]
  keep3 <- symv != "" & !is.na(symv)
  cnt <- cnt[keep3, ]; rownames(cnt) <- symv[keep3]
  cnt <- cnt[order(rownames(cnt)), ]
  cnt <- cnt[!duplicated(rownames(cnt)), ]     # first occurrence per symbol
  d <- list(counts = cnt, coldata = map)
  saveRDS(d, cntf)
  cat("downloaded counts:", nrow(d$counts), "genes x", ncol(d$counts), "samples\n")
}

## -- 2. FOLR2+ TAM signature score (ssGSEA, checkpointed) --
sigf <- file.path(base, "03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv")
sig <- fread(sigf)
sig_pass <- sig[sig$p_val_adj < 0.01 & sig$avg_log2FC > 0.5, ]
sig_top30 <- head(sig_pass[order(-sig_pass$avg_log2FC)]$gene, 30)
vstf <- file.path(wdir, "tcga_vst.rds")
if (file.exists(vstf)) {
  vst <- readRDS(vstf)
} else {
  cds <- DESeqDataSetFromMatrix(countData = d$counts, colData = d$coldata, design = ~ 1)
  cds <- estimateSizeFactors(cds, type = "poscounts")
  vst <- assay(varianceStabilizingTransformation(cds, blind = TRUE))
  saveRDS(vst, vstf)
  cat("vst:", nrow(vst), "x", ncol(vst), "\n")
}
sig_genes <- intersect(sig_pass$gene, rownames(vst))
sspar <- ssgseaParam(vst, list(FOLR2TAM = sig_genes))
ss <- gsva(sspar, verbose = FALSE)
folr2_score <- as.numeric(ss["FOLR2TAM", ]); names(folr2_score) <- colnames(ss)
fwrite(data.frame(patient = names(folr2_score), folr2tam_ssgsea = folr2_score),
       file.path(outdir, "M3a_tcga_folr2tam_score.csv"), row.names = FALSE)

## -- 3. WGCNA --
expr <- vst[, names(folr2_score)]
mads <- apply(expr, 1, mad)
expr <- expr[mads > 0, ][rank(-mads[mads > 0]) <= 5000, ]
datExpr <- t(expr)                      # samples x genes
disableWGCNAThreads()                   # multithreaded pickSoftThreshold crashes here
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
cat("WGCNA input:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")

# traits aligned to samples (clinical from GDC API)
clin <- as.data.frame(rbindlist(list(as.data.table(GDCquery_clinic("TCGA-COAD")),
                                     as.data.table(GDCquery_clinic("TCGA-READ"))),
                               fill = TRUE))
stg <- clin$ajcc_pathologic_stage[match(names(folr2_score), clin$submitter_id)]
stg <- suppressWarnings(as.numeric(sub("[A-D]$", "", sub("Stage ", "", stg))))
agec <- clin$age_at_index[match(names(folr2_score), clin$submitter_id)]
age <- suppressWarnings(as.numeric(sub(" days.*", "", agec))) / 365.25
traits <- data.frame(folr2tam = folr2_score[names(folr2_score)],
                     stage = stg, age = age)

powers <- 1:20
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                         verbose = 0)
pw <- sft$powerEstimate
if (is.na(pw)) pw <- powers[which.max(sft$fitIndices$SFT.R^2)]
cat("soft power:", pw, "\n")
net <- blockwiseModules(datExpr, power = pw, networkType = "signed",
                        TOMType = "signed", minModuleSize = 30,
                        mergeCutHeight = 0.25, numericLabels = TRUE,
                        pamRespectsDendro = FALSE, maxBlockSize = 8000,
                        verbose = 0)
moduleColors <- labels2colors(net$colors)
MEs <- orderMEs(net$MEs)
cat("modules:", length(unique(moduleColors)), "\n")

# module-trait correlations
MEs_al <- MEs[rownames(MEs) %in% rownames(traits), , drop = FALSE]
tr_al <- traits[rownames(MEs_al), ]
corM <- cor(MEs_al, tr_al, use = "pairwise.complete.obs")
pM <- corPvalueStudent(corM, colSums(!is.na(MEs_al)) + colSums(!is.na(tr_al)) -
                         nrow(MEs_al) - 1)
adj <- pmin(1, pM * nrow(pM))            # BH over all module-trait tests
mt <- data.frame(module = rep(rownames(corM), ncol(corM)),
                 trait = rep(colnames(corM), each = nrow(corM)),
                 cor = as.numeric(corM), p = as.numeric(pM),
                 p_bh = as.numeric(adj))
fwrite(mt, file.path(outdir, "M3a_module_trait_correlation.csv"), row.names = FALSE)
sig_mods <- unique(mt$module[mt$p_bh < 0.05 & mt$trait == "folr2tam"])
cat("modules significant for FOLR2+ score (BH<0.05):", paste(sig_mods, collapse = ","), "\n")

# hub genes (kME) for significant modules
kME <- signedKME(datExpr, MEs, outputColumnName = "")
hub <- do.call(rbind, lapply(names(sig_mods), function(md) {
  col <- paste0("kME", md)
  if (!col %in% colnames(kME)) return(NULL)
  g <- data.frame(module = md, gene = rownames(kME),
                  kME = kME[[col]])[order(-kME[[col]]), ]
  head(g, 10)
}))
if (!is.null(hub)) fwrite(hub, file.path(outdir, "M3a_hub_genes.csv"), row.names = FALSE)

# module gene lists
mg <- data.frame(gene = colnames(datExpr), module = moduleColors)
fwrite(mg, file.path(outdir, "M3a_module_gene_lists.csv"), row.names = FALSE)

saveRDS(list(net = net, MEs = MEs, moduleColors = moduleColors,
             datExpr_genes = colnames(datExpr), power = pw,
             folr2_score = folr2_score), file.path(wdir, "M3a_wgcna.rds"))

## -- 4. outputs --
sm <- data.frame(n_samples = ncol(datExpr), n_genes = ncol(datExpr),
                 soft_power = pw, n_modules = length(unique(moduleColors)),
                 n_sig_folr2_modules = length(sig_mods),
                 sig_modules = paste(sig_mods, collapse = ";"))
fwrite(sm, file.path(outdir, "M3a_summary.csv"), row.names = FALSE)
write("M3a complete", file.path(outdir, ".done_m3a"))
cat("M3a complete\n")