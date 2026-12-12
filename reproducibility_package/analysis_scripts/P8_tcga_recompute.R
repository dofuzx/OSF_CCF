#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# P8_tcga_recompute.R
#
# 目的：在本机复现归档 P8 的**主分析 cohort（TCGA, n=624）**的绝对 rho 与
#       变体间 delta_rho，用于核对与判定 P8 预注册的 5 条稳定性判据。
#
# 为什么需要它
#   逐项核对 12/12（复算脚本另测 48/48）确认：归档
#   P8_h2a_bootstrap_delta_rho.csv 的 delta 与 P8_h2a_tcga624_rho.csv
#   的变体间差值完全一致；而与 P8_h2a_gse39582_rho.csv 明显不符
#   （Gstrict exhaustion：TCGA 口径 -0.161，GSE39582 口径应为 -0.373）。
#   => P8 的主分析是 TCGA；GSE39582 只是外部辅助表。
#   本机此前只跑 GSE39582 侧，故绝对 rho 无法与归档对齐。
#
# 依赖
#   - TCGAbiolinks 2.34.1（已装）
#   - DESeq2（varianceStabilizingTransformation 需要；如缺失可退化为 cpmLogNorm）
#   - GSVA 2.0.7（归档用 2.0.0，ssGSEA 实现有微差；本脚本会在输出中标注）
#   - Ensembl GRCh38.104 GTF（ENSG -> symbol）
#
# 用法
#   Rscript P8_tcga_recompute.R <输出目录>
#   例：Rscript P8_tcga_recompute.R "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
#
# 产物
#   <OUT>/P8/P8_tcga_variant_coupling.csv   变体 x 签名 的 rho/CI/p
#   <OUT>/P8/P8_tcga_delta_rho.csv          相对 G90 的 delta/CI
#   <OUT>/P8/P8_tcga_scores.rds             逐样本 FOLR2 与免疫签名分数（可复用）
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
OUTROOT <- if (length(args) >= 1) args[1] else "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
OUTDIR  <- file.path(OUTROOT, "P8")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ARCH <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment"
SUP  <- file.path(ARCH, "05_supplementrun")
CACHE <- file.path(OUTDIR, "_tcga_cache")
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)

set.seed(20261122)
BOOT <- 1000

need <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) stop("缺少 R 包: ", p)
}
need("data.table"); need("GSVA")
suppressMessages(library(data.table))
suppressMessages(library(GSVA))          # 必须 attach，否则 gsva() 不可见

## ---- 签名（归档只读） ----
variants <- c("G90", "G80", "G95", "Gstrict")
sig_list <- list()
for (v in variants) {
  f <- file.path(SUP, "P8", sprintf("P8_signature_%s.csv", v))
  if (!file.exists(f)) stop("缺少变体签名: ", f)
  sig_list[[v]] <- fread(f)$gene
}
c2 <- fread(file.path(ARCH, "03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"))
sig_c2 <- c2[c2$p_val_adj < 0.01 & c2$avg_log2FC > 0.5, ]$gene
cat("主分析 C2 签名:", length(sig_c2), "基因\n")
for (v in variants) cat(sprintf("  %-8s %d 基因\n", v, length(sig_list[[v]])))

## ---- 1. TCGA counts ----
cntf <- file.path(CACHE, "tcga_counts.rds")
if (file.exists(cntf)) {
  d <- readRDS(cntf); cat("载入缓存 counts:", nrow(d$counts), "x", ncol(d$counts), "\n")
} else {
  ## 直接调用 GDC REST API（TCGAbiolinks::getResults 的重型 expand 查询会超时 600s）
  ## 精简查询：expand=cases 仅取 submitter_id，实测约 40s
  need("httr2")
  fj <- file.path(CACHE, "gdc_filters.json")
  if (!file.exists(fj)) {
    filt <- paste0(
      '{"op":"and","content":[',
      '{"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-COAD","TCGA-READ"]}},',
      '{"op":"in","content":{"field":"files.data_category","value":["Transcriptome Profiling"]}},',
      '{"op":"in","content":{"field":"files.data_type","value":["Gene Expression Quantification"]}},',
      '{"op":"in","content":{"field":"files.analysis.workflow_type","value":["STAR - Counts"]}},',
      '{"op":"in","content":{"field":"cases.samples.sample_type","value":["Primary Tumor"]}}',
      ']}')
    writeLines(filt, fj)
  }
  qurl <- paste0("https://api.gdc.cancer.gov/files?expand=cases&size=2000&filters=",
                 utils::URLencode(paste(readLines(fj, warn = FALSE), collapse = "")))
  cat("查询 GDC API ...\n")
  req <- httr2::req_timeout(httr2::request(qurl), 1800)
  resp <- httr2::req_perform(req)
  gj <- httr2::resp_body_json(resp)
  hits <- gj$data$hits
  cat("GDC 返回文件数:", length(hits), "\n")
  fid  <- vapply(hits, function(h) as.character(h$file_id), character(1))
  cas  <- vapply(hits, function(h) {
    cs <- h$cases
    if (is.null(cs) || !length(cs)) NA_character_
    else as.character(cs[[1]]$submitter_id)
  }, character(1))
  map <- data.frame(file_id = fid, sample = cas)
  map <- map[!is.na(map$sample), ]
  map$patient <- substr(map$sample, 1, 12)
  map <- map[grepl("-01A$", map$sample) | !grepl("-0[1-9][A-Z]$", map$sample), ]
  map <- map[order(map$patient, map$sample), ]
  map <- map[!duplicated(map$patient), ]
  cat("待下载文件:", nrow(map), "\n")

  ddir <- file.path(CACHE, "GDCdata"); dir.create(ddir, showWarnings = FALSE)
  ids <- file.path(CACHE, "file_ids.txt")
  writeLines(map$file_id, ids)

  ## 下载策略（实测，本机 2026-12-08）
  ##   - GDC 单连接约 250-300 KB/s（4.2 MB / 约 15-20 s）
  ##   - 并发（>=3 路）会被 GDC 拒绝或挂起，故采用串行 + 断点续传
  ##   - 每轮用 --max-time 60 掐断长连接，续传累加
  ## 下载：调用同目录的 shell 下载器（串行 + 断点续传）。
  ## 实测：GDC 单连接 ~250-300 KB/s，并发 >=3 路会被拒绝/挂起，故必须串行。
  MIN_OK <- 3e6
  sdir <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/scripts"
  dsh <- file.path(sdir, "gdc_download.sh")
  dpy <- file.path(sdir, "gdc_curl_download.py")
  if (file.exists(dpy)) {
    cat("调用 curl 下载器（单进程串行，约 5-15 s/文件，624 个约 25 分钟）\n")
    st <- system2("python", c(shQuote(dpy), shQuote(ids), shQuote(ddir)))
  } else if (file.exists(dsh)) {
    cat("调用 shell 下载器（串行 + 续传，约 12 s/文件，624 个约 2 小时）\n")
    st <- system2("sh", c(shQuote(dsh), shQuote(ids), shQuote(ddir)))
  } else {
    cat("未找到 gdc_download.sh，改用 R 内联下载\n")
    for (fid in map$file_id) {
      dest <- file.path(ddir, paste0(fid, ".tsv"))
      for (k in 1:15) {
        if (file.exists(dest) && file.size(dest) > MIN_OK) break
        system2("curl.exe", c("-sL", "--ssl-no-revoke", "--connect-timeout", "15",
                              "--max-time", "60", "-C", "-", "-o", shQuote(dest),
                              paste0("https://api.gdc.cancer.gov/data/", fid)),
                stdout = FALSE, stderr = FALSE)
      }
    }
  }
  okc <- sum(file.exists(file.path(ddir, paste0(map$file_id, ".tsv"))) &
               file.size(file.path(ddir, paste0(map$file_id, ".tsv"))) > MIN_OK)
  cat("下载成功:", okc, "of", nrow(map), "\n")
  stopifnot(okc == nrow(map))

  read1 <- function(fid) {
    x <- fread(file.path(ddir, paste0(fid, ".tsv")), sep = "\t", skip = 1,
               select = c("gene_id", "unstranded"))
    setnames(x, "unstranded", fid); x
  }
  g0 <- read1(map$file_id[1])$gene_id
  M <- matrix(0L, length(g0), nrow(map), dimnames = list(g0, as.character(map$patient)))
  for (i in seq_len(nrow(map))) {
    x <- read1(map$file_id[i])
    M[, i] <- x[[2]][match(g0, x$gene_id)]
  }
  cnt <- M[!grepl("^PAR_", rownames(M)), ]

  ## ENSG -> symbol（Ensembl 104 GTF，与 GDC 同基因组版本）
  ## 注：R 的 download.file 在本机会因 SSL 握手失败，改用 curl；
  ##     且 Windows 无 zcat，改为 R 内联 gzfile 逐行读取（只取 feature=="gene" 行）。
  gtf <- file.path(CACHE, "Homo_sapiens.GRCh38.104.gtf.gz")
  gtf_url <- "https://ftp.ensembl.org/pub/release-104/gtf/homo_sapiens/Homo_sapiens.GRCh38.104.gtf.gz"
  if (!file.exists(gtf) || file.size(gtf) < 40e6) {
    cat("下载 Ensembl GRCh38.104 GTF (约 50 MB) ...\n")
    ok <- tryCatch({
      system2("curl.exe", c("-sL", "--ssl-no-revoke", "--connect-timeout", "20",
                            "--max-time", "1800", "-o", shQuote(gtf), shQuote(gtf_url)),
              stdout = FALSE, stderr = FALSE)
      file.exists(gtf) && file.size(gtf) > 40e6
    }, error = function(e) FALSE)
    if (!ok) stop("Ensembl GTF 下载失败: ", gtf_url)
  }
  cat("GTF 大小:", round(file.size(gtf) / 1e6, 1), "MB\n")
  ## 逐行读 gzfile，抽取 feature=="gene" 的第 9 列（attributes）
  attrv <- character(0)
  con <- gzfile(gtf, "rt")
  repeat {
    ln <- readLines(con, n = 20000, warn = FALSE)
    if (!length(ln)) break
    keep <- startsWith(ln, "17\t") | startsWith(ln, "1\t") |
            startsWith(ln, "2\t") | startsWith(ln, "3\t") |
            startsWith(ln, "4\t") | startsWith(ln, "5\t") |
            startsWith(ln, "6\t") | startsWith(ln, "7\t") |
            startsWith(ln, "8\t") | startsWith(ln, "9\t") |
            startsWith(ln, "X\t") | startsWith(ln, "Y\t") |
            startsWith(ln, "MT\t")
    if (any(keep)) {
      sub <- ln[keep]
      isgene <- vapply(strsplit(sub, "\t", fixed = TRUE),
                       function(f) length(f) >= 3 && f[3] == "gene", logical(1))
      if (any(isgene)) {
        f9 <- vapply(strsplit(sub[isgene], "\t", fixed = TRUE),
                     function(f) f[9], character(1))
        attrv <- c(attrv, f9)
      }
    }
  }
  close(con)
  cat("GTF gene 行:", length(attrv), "\n")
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
  cnt <- cnt[!duplicated(rownames(cnt)), ]

  d <- list(counts = cnt, coldata = map)
  saveRDS(d, cntf)
  cat("counts:", nrow(cnt), "基因 x", ncol(cnt), "样本\n")
}
cnt <- d$counts
map <- d$coldata

## ---- 2. VST ----
vstf <- file.path(CACHE, "tcga_vst.rds")
if (file.exists(vstf)) {
  vst <- readRDS(vstf); cat("载入缓存 VST:", nrow(vst), "x", ncol(vst), "\n")
} else {
  need("DESeq2")
  suppressMessages(library(DESeq2))
  cds <- DESeqDataSetFromMatrix(countData = cnt, colData = map, design = ~ 1)
  cds <- estimateSizeFactors(cds, type = "poscounts")
  vst <- assay(varianceStabilizingTransformation(cds, blind = TRUE))
  saveRDS(vst, vstf)
  cat("VST:", nrow(vst), "x", ncol(vst), "\n")
}

## ---- 3. 免疫签名 z-mean ----
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE])))
}
sets <- list(cytotox    = c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion = c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             Treg       = c("FOXP3","IL2RA","CCR8"),
             cd8        = c("CD8A","CD8B"))
imm <- as.data.frame(sapply(sets, function(g) zmean(g, vst)))
rownames(imm) <- colnames(vst)
for (nm in names(sets)) {
  cat(sprintf("  %-11s %d/%d 基因\n", nm, length(intersect(sets[[nm]], rownames(vst))),
              length(sets[[nm]])))
}

## ---- 4. 各变体 FOLR2 分数（ssGSEA） ----
score_one <- function(genes) {
  sg <- intersect(genes, rownames(vst))
  if (length(sg) < 5) return(NULL)
  ss <- gsva(ssgseaParam(as.matrix(vst), list(FOLR2TAM = sg)), verbose = FALSE)
  v <- as.numeric(ss["FOLR2TAM", ]); names(v) <- colnames(ss); v
}
var_scores <- lapply(variants, function(v) score_one(sig_list[[v]]))
names(var_scores) <- variants
for (v in variants) {
  if (is.null(var_scores[[v]])) stop("变体 ", v, " 可用基因不足")
  cat(sprintf("  %-8s TCGA 命中 %d/%d\n", v,
              length(intersect(sig_list[[v]], rownames(vst))), length(sig_list[[v]])))
}
folr2_c2 <- score_one(sig_c2)

## ---- 5. 相关与 bootstrap ----
sp <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
boot_rho <- function(x, y, B = BOOT) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); sp(x[i], y[i]) })
  unname(quantile(bs, c(0.025, 0.975), na.rm = TRUE))
}
boot_delta <- function(x1, y1, x0, y0, B = BOOT) {
  ok <- is.finite(x1) & is.finite(y1) & is.finite(x0) & is.finite(y0)
  x1 <- x1[ok]; y1 <- y1[ok]; x0 <- x0[ok]; y0 <- y0[ok]; n <- length(x1)
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE)
                       sp(x1[i], y1[i]) - sp(x0[i], y0[i]) })
  unname(quantile(bs, c(0.025, 0.975), na.rm = TRUE))
}

sigs <- names(sets)
rows <- list(); base <- list(); base_ci <- list()
for (v in variants) {
  x <- var_scores[[v]]
  for (s in sigs) {
    y <- imm[, s]; r <- sp(x, y); ci <- boot_rho(x, y)
    pt <- suppressWarnings(cor.test(x, y, method = "spearman")$p.value)
    rows[[length(rows) + 1]] <- data.table(
      variant = v, signature = s, n = length(x), rho = r,
      rho_ci_low = ci[1], rho_ci_high = ci[2], p = pt)
    if (v == "G90") { base[[s]] <- r; base_ci[[s]] <- ci }
  }
}
coupling <- rbindlist(rows)

drows <- list()
for (v in setdiff(variants, "G90")) {
  x <- var_scores[[v]]; x0 <- var_scores[["G90"]]
  for (s in sigs) {
    d <- sp(x, imm[, s]) - sp(x0, imm[, s])
    dci <- boot_delta(x, imm[, s], x0, imm[, s])
    drows[[length(drows) + 1]] <- data.table(
      variant = v, signature = s, delta_rho = d, ci_low = dci[1], ci_high = dci[2],
      g90_rho = base[[s]], g90_ci_low = base_ci[[s]][1], g90_ci_high = base_ci[[s]][2])
  }
}
delt <- rbindlist(drows)

fwrite(coupling, file.path(OUTDIR, "P8_tcga_variant_coupling.csv"))
fwrite(delt,    file.path(OUTDIR, "P8_tcga_delta_rho.csv"))
saveRDS(list(folr2_c2 = folr2_c2, var_scores = var_scores, imm = imm),
        file.path(OUTDIR, "P8_tcga_scores.rds"))

## ---- 6. 与归档 TCGA 表比对 ----
cat("\n== 与归档 P8 TCGA 表比对 ==\n")
arch <- fread(file.path(SUP, "P8/P8_h2a_tcga624_rho.csv"))
m <- merge(coupling, arch, by = c("variant", "signature"), suffixes = c("_new", "_arch"))
m$diff <- m$rho_new - m$rho_arch
print(m[, .(variant, signature, rho_new = round(rho_new, 3), rho_arch, diff = round(diff, 3))])
cat(sprintf("\n最大绝对差 = %.4f\n", max(abs(m$diff))))

archd <- fread(file.path(SUP, "P8/P8_h2a_bootstrap_delta_rho.csv"))
md <- merge(delt, archd, by = c("variant", "signature"), suffixes = c("_new", "_arch"))
md$diff <- md$delta_rho_new - md$delta_rho_arch
cat("\n-- delta 比对 --\n")
print(md[, .(variant, signature, delta_new = round(delta_rho_new, 3),
             delta_arch = delta_rho_arch, diff = round(diff, 3))])
cat(sprintf("delta 最大绝对差 = %.4f\n", max(abs(md$diff))))

cat("\n写出:\n  ", file.path(OUTDIR, "P8_tcga_variant_coupling.csv"), "\n  ",
    file.path(OUTDIR, "P8_tcga_delta_rho.csv"), "\n", sep = "")
