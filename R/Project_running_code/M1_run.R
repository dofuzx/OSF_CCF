# M1_run.R — executable per preregistration B1–B4 (registration-locked version)
# Input: 01_data/metagenome/{species_profiles.tsv, meta_all.tsv, KEGG_profiles_crc_meta.tsv}
# Output: 03_outputs/M1_microbiome/{per-cohort results, meta tables, focus KO tests, sensitivity}
suppressMessages({
  library(Maaslin2); library(dplyr); library(metafor); library(tidyr)
})
set.seed(20261122)
base   <- "/mnt/results/experiment"
datdir <- file.path(base, "01_data/metagenome")
outdir <- file.path(base, "03_outputs/M1_microbiome")
wdir   <- "/workspace/M1_maaslin"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Load species profiles (Wirbel Zenodo 3517209, mOTUs 2.0.0 raw counts; Deviation D2) ----
prof <- read.delim(file.path(datdir, "species_profiles.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
cat("Species profile dims:", dim(prof)[1], "species x", dim(prof)[2] - 1, "samples\n")
mat <- as.matrix(prof)                              # species rows x sample cols
rownames(mat) <- rownames(prof)                     # species names are rownames (header col1 is a sample ID)
abund <- as.data.frame(t(mat))                      # samples x species
abund[] <- lapply(abund, as.numeric)

## ---- 2. Metadata: map by Study prefix to the 9 preregistered cohorts ----
meta <- read.delim(file.path(datdir, "meta_all.tsv"), stringsAsFactors = FALSE,
                   na.strings = c("NA", "TODO", ""))
study_map <- c("FR-CRC" = "ZellerG_2014", "AT-CRC" = "FengQ_2015",
               "CN-CRC" = "YuJ_2015", "US-CRC" = "VogtmannE_2016",
               "US-CRC-2" = "HanniganGD_2017", "DE-CRC" = "WirbelJ_2018",
               "IT-CRC" = "ThomasAM_2019_a", "IT-CRC-2" = "ThomasAM_2019_b",
               "JP-CRC" = "YachidaS_2019")
meta$cohort <- unname(study_map[meta$Study])
meta <- subset(meta, !is.na(cohort) & Group %in% c("CRC", "CTR"))
shared <- intersect(rownames(abund), meta$Sample_ID)
abund <- abund[shared, ]; meta <- meta[match(shared, meta$Sample_ID), ]
cat("Samples after inclusion rules:", nrow(meta), "| cohorts:",
    paste(sort(unique(meta$cohort)), collapse = ", "), "\n")

## ---- 3. Per-cohort MaAsLin2 (B1), generic over feature matrix ----
run_one <- function(co, fm = abund, tag = "") {
  idx <- meta$cohort == co
  if (sum(idx) < 20 || length(unique(meta$Group[idx])) < 2) return(NULL)
  a <- fm[idx, , drop = FALSE]; m <- meta[idx, , drop = FALSE]
  keep <- colMeans(a > 0, na.rm = TRUE) >= 0.10   # 10% prevalence filter
  keep[is.na(keep)] <- FALSE
  a <- a[, keep, drop = FALSE]
  cc <- complete.cases(a)
  a <- a[cc, , drop = FALSE]; m <- m[cc, , drop = FALSE]
  if (nrow(a) < 20 || ncol(a) == 0) return(NULL)
  rownames(a) <- rownames(m) <- m$Sample_ID          # MaAsLin2 matches on rownames
  cov <- names(m)[names(m) %in% c("age", "sex", "bmi", "Age", "Gender", "BMI")]
  # drop covariates with <2 unique non-NA values in this cohort (e.g. Vogtmann Gender)
  cov <- cov[vapply(m[cov], function(x) length(unique(na.omit(x))) >= 2, TRUE)]
  m$study_condition <- factor(m$Group, levels = c("CTR", "CRC"))
  # MaAsLin2 file input (data.frame path broken in this version): features x samples
  # Anonymous feature IDs survive read.table make.names mangling
  idmap <- data.frame(id = paste0("SP", seq_len(ncol(a))), name = colnames(a),
                      stringsAsFactors = FALSE)
  a_id <- a; colnames(a_id) <- idmap$id
  tmpd <- file.path(wdir, paste0("maaslin_", co, tag))
  dir.create(tmpd, recursive = TRUE, showWarnings = FALSE)
  ftsv <- file.path(tmpd, "features.tsv"); mdtsv <- file.path(tmpd, "metadata.tsv")
  write.table(t(a_id), ftsv, sep = "\t", quote = FALSE, col.names = NA)
  write.table(m[, unique(c("study_condition", cov)), drop = FALSE],
              mdtsv, sep = "\t", quote = FALSE, col.names = NA)
  fit <- Maaslin2(ftsv, mdtsv, output = tmpd,
                  analysis_method = "LM", transform = "LOG",
                  normalization = "TSS",
                  fixed_effects = c("study_condition", cov),
                  reference = "study_condition,CTR",
                  max_significance = 1, standardize = TRUE,
                  plot_scatter = FALSE, plot_heatmap = FALSE)
  system(paste0("cp -r ", tmpd, " '", file.path(outdir, paste0("maaslin_", co, tag)), "'"))
  r <- fit$results[fit$results$metadata == "study_condition" &
                     fit$results$value == "CRC",
                   c("feature", "coef", "stderr", "pval", "qval")]
  if (nrow(r) == 0) return(NULL)
  r$feature <- idmap$name[match(r$feature, idmap$id)]   # back to original feature names
  r$cohort <- co; r
}
fe_meta <- function(res) {
  res <- res |> filter(!is.na(pval), !is.na(coef), !is.na(stderr), stderr > 0)
  if (nrow(res) == 0 || length(unique(res$feature)) == 0) {
    return(data.frame(feature = character(), k = integer(), fe_p = numeric(),
                      fe_coef = numeric(), fe_se = numeric(), n_pos = integer(),
                      concordant = logical()))
  }
  res |>
    group_by(feature) |> filter(n_distinct(cohort) >= 6) |>
    group_modify(~ {
      mfit <- metafor::rma(yi = coef, sei = stderr, method = "FE", data = .x)  # FE (metagen removed in metafor 5.x)
      data.frame(k = nrow(.x), fe_p = as.numeric(mfit$pval), fe_coef = as.numeric(mfit$b),
                 fe_se = as.numeric(mfit$se), n_pos = sum(sign(.x$coef) > 0),
                 concordant = sum(sign(.x$coef) > 0) %in% c(0, nrow(.x)))
    }) |> as.data.frame()
}

cat("== B1/B2: species differential abundance ==\n")
res <- bind_rows(lapply(sort(unique(na.omit(meta$cohort))), run_one))
write.csv(res, file.path(outdir, "per_cohort_species_results.csv"), row.names = FALSE)
meta_res <- fe_meta(res)
write.csv(meta_res, file.path(outdir, "species_meta_fixed_effect.csv"), row.names = FALSE)
cat("Species meta:", nrow(meta_res), "species pooled (>=6 cohorts); BH-FDR sig:",
    sum(p.adjust(meta_res$fe_p, "BH") < 0.05), "\n")

## ---- 5. Focus KO tests (B3: bile acid bai, butyrate, tryptophan, choline) ----
# Verified KEGG entries: baiA=K15869, baiB=K15868 (map00121 secondary bile acid
# biosynthesis); buk=K00929, ptb=K00634, BCoAT atoD/atoA=K01034/K01035 (map00650
# butanoate metabolism); tnaA=K01667 (tryptophanase, map00380); cutC=K20038
# (choline trimethylamine-lyase). baiCD/baiH have no clean KO mapping in KEGG.
focus_kos <- c("K15869", "K15868", "K00929", "K00634", "K01034", "K01035",
               "K01667", "K20038")
kegg1 <- read.delim(file.path(datdir, "KEGG_profiles_crc_meta.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
kegg2 <- read.delim(file.path(datdir, "kegg_external.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
mk1 <- as.matrix(kegg1); rownames(mk1) <- rownames(kegg1)  # KO ids are rownames
mk2 <- as.matrix(kegg2); rownames(mk2) <- rownames(kegg2)
stopifnot(identical(rownames(mk1), rownames(mk2)))
kos <- rownames(mk1)
mat_k <- cbind(mk1, mk2[, setdiff(colnames(mk2), colnames(mk1)), drop = FALSE])
cat("KEGG profile dims:", length(kos), "KOs x", ncol(mat_k) - 1, "samples;",
    sum(kos %in% focus_kos), "of 8 focus KOs present (baiA/K15869 and cutC/K20038",
    "absent from mOTUS KO profiles)\n")
abund_k <- as.data.frame(t(mat_k))                  # samples x KOs
abund_k[] <- lapply(abund_k, as.numeric)
abund_k <- abund_k[, intersect(focus_kos, colnames(abund_k)), drop = FALSE]
shared_k <- intersect(rownames(abund_k), meta$Sample_ID)
abund_k <- abund_k[shared_k, , drop = FALSE]
res_k <- bind_rows(lapply(sort(unique(na.omit(meta$cohort))),
                          function(co) run_one(co, fm = abund_k, tag = "_KO")))
write.csv(res_k, file.path(outdir, "per_cohort_focusKO_results.csv"), row.names = FALSE)
meta_k <- fe_meta(res_k)
meta_k$focus_gene <- c(K15869 = "baiA", K15868 = "baiB", K00929 = "buk",
                       K00634 = "ptb", K01034 = "atoD/BCoAT-alpha",
                       K01035 = "atoA/BCoAT-beta", K01667 = "tnaA",
                       K20038 = "cutC")[meta_k$feature]
write.csv(meta_k, file.path(outdir, "focusKO_meta_fixed_effect.csv"), row.names = FALSE)
cat("Focus KO meta:", nrow(meta_k), "KOs pooled; BH-FDR sig:",
    sum(p.adjust(meta_k$fe_p, "BH") < 0.05, na.rm = TRUE), "\n")

## ---- 5b. Sensitivity: CLR-limma + permutation (Deviations D1; replaces ANCOM-BC2) ----
clr <- function(A) {                                # per-sample CLR of samples x species
  L <- log(A + 0.5 * min(A[A > 0]))
  L - rowMeans(L)
}
sens_one <- function(co) {
  idx <- which(meta$cohort == co)
  if (length(idx) < 20) return(NULL)
  a <- abund[idx, , drop = FALSE]; m <- meta[idx, , drop = FALSE]
  keep <- colMeans(a > 0, na.rm = TRUE) >= 0.10
  keep[is.na(keep)] <- FALSE
  a <- a[, keep, drop = FALSE]
  cc <- complete.cases(a) & complete.cases(m[, c("Age", "BMI", "Gender"), drop = FALSE])
  a <- a[cc, , drop = FALSE]; m <- m[cc, , drop = FALSE]
  if (nrow(a) < 20 || ncol(a) == 0) return(NULL)
  covs <- data.frame(Age = m$Age, BMI = m$BMI, Gender = factor(m$Gender),
                     stringsAsFactors = FALSE)
  ok <- vapply(covs, function(x) length(unique(na.omit(x))) >= 2, TRUE)
  covs <- covs[, ok, drop = FALSE]
  y <- as.numeric(m$Group == "CRC")
  X_s <- clr(as.matrix(a))                        # samples x species (per-sample CLR)
  dmat <- model.matrix(~ y + ., data = covs)
  dmat <- dmat[, colSums(abs(dmat)) > 0, drop = FALSE]
  fit <- limma::eBayes(limma::lmFit(t(X_s), dmat))   # species x samples
  b_obs <- fit$coefficients[, "y"]
  # fast permutation of the covariate-residualized group coefficient (10,000)
  Ry <- as.numeric(residuals(lm(y ~ ., data = covs)))
  RXs <- residuals(lm.fit(dmat, X_s))             # samples x species, residualized
  RX <- t(RXs)                                    # species x samples
  set.seed(20261122)
  B <- replicate(10000, RX %*% sample(Ry))        # species x 10000 null coefficients
  perm_p <- rowMeans(abs(B) >= abs(b_obs))
  data.frame(feature = colnames(X_s), coef = b_obs, pval = fit$p.value[, "y"],
             perm_p = perm_p, cohort = co)
}
sens <- bind_rows(lapply(sort(unique(na.omit(meta$cohort))), sens_one))
write.csv(sens, file.path(outdir, "sensitivity_clr_limma.csv"), row.names = FALSE)
cat("Sensitivity:", nrow(sens), "feature-cohort tests;", length(unique(sens$cohort)), "cohorts\n")

## ---- 6. Outputs for M4/M5: per-sample feature table ----
saveRDS(list(abund = abund, meta = meta, abund_ko = abund_k, meta_res = meta_res),
        file.path(outdir, "M1_feature_table.rds"))
write("M1 analysis complete", file.path(outdir, ".done"))
cat("M1 analysis complete\n")
