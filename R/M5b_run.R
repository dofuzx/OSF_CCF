# M5b_run.R — D2: AC-ICAM配对组织菌群 taxa vs FOLR2+ TAM评分（Spearman + BH）
#              E1: 中介分析 X(菌群)→M(FOLR2+评分)→Y(OS)，bootstrap 1,000
# 数据源：Roelands Nat Med 2023 MOESM4（16S 246对肿瘤/正常 + WGS MetaPhlAn2 167 + RNA-seq 348）
# checkpoint: /workspace/M5_objects/M5b_*.rds
suppressMessages({library(data.table); library(GSVA); library(survival); library(splines)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M5_mechanism")
wdir   <- "/workspace/M5_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE); dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

## ---------- 1. 数据加载与样本链接 ----------
ck_load <- file.path(wdir, "M5b_data.rds")
if (file.exists(ck_load)) {
  dat <- readRDS(ck_load); cat("checkpoint: M5b data loaded\n")
} else {
  ## RNA-seq GRCh38（quantile normalized log2）
  rn <- fread(file.path(wdir, "ac_icam_rnaseq_grch38.csv"), skip = 1, header = TRUE, check.names = FALSE)
  rn_mat <- as.matrix(rn[, -1]); dimnames(rn_mat) <- list(rn$V1, colnames(rn)[-1])
  rn_mat <- rn_mat[!is.na(rownames(rn_mat)) & rownames(rn_mat) != "", ]
  mode(rn_mat) <- "numeric"
  ## 基因去重：行均值最大者保留（GSVA要求唯一rownames）
  mo <- order(-rowMeans(rn_mat)); rn_mat <- rn_mat[mo, ]
  kf <- !duplicated(rownames(rn_mat))
  rn_mat <- rn_mat[kf, ]
  ## RNA样本名 Pxxxx-PT-01-A-01 → 患者ID
  rna_pt <- sub("-(A|D)-\\d+$", "", colnames(rn_mat))          # = Sample ID (…-PT-01)
  rna_pid <- sub("-PT-\\d+$", "", rna_pt)                       # = Patient_ID
  ## 16S 相对丰度（246肿瘤+246正常，16S-rRNA）
  s16 <- fread(file.path(wdir, "ac_icam_16s_relabund.csv"), skip = 1, header = TRUE, check.names = FALSE)
  m16 <- as.matrix(s16[, -1]); dimnames(m16) <- list(s16$Taxa, colnames(s16)[-1]); mode(m16) <- "numeric"
  ## 行 = 完整谱系串（D_0…D_5），属 = D_5__后最后一个token
  tx <- rownames(m16)
  genus_keys <- vapply(strsplit(tx, " "), function(v) {
    g <- grep("^D_5__", v, value = TRUE)
    if (length(g)) sub("^D_5__", "", g[length(g)]) else NA_character_
  }, "")
  ## WGS MetaPhlAn2 属/种（167肿瘤）
  wg <- fread(file.path(wdir, "ac_icam_16s_genus.csv"), skip = 1, header = TRUE, check.names = FALSE)
  wg_mat <- as.matrix(wg[, -1]); dimnames(wg_mat) <- list(wg$V1, colnames(wg)[-1]); mode(wg_mat) <- "numeric"
  wsp <- fread(file.path(wdir, "ac_icam_16s_species.csv"), skip = 1, header = TRUE, check.names = FALSE)
  wsp_mat <- as.matrix(wsp[, -1]); dimnames(wsp_mat) <- list(wsp$V1, colnames(wsp)[-1]); mode(wsp_mat) <- "numeric"
  ## 16S样本ID Pxxxx-AN/PT-01-D-01 → 患者ID + 类型
  p16 <- sub("-(A|D)-\\d+$", "", colnames(m16))
  t16 <- ifelse(grepl("-AN-", colnames(m16)), "Normal", "Tumor")
  pid16 <- sub("-(AN|PT)-\\d+$", "", p16)
  pw <- sub("-(A|D)-\\d+$", "", colnames(wg_mat)); pidw <- sub("-(AN|PT)-\\d+$", "", pw)
  pws <- sub("-(A|D)-\\d+$", "", colnames(wsp_mat)); pidws <- sub("-(AN|PT)-\\d+$", "", pws)
  ## 临床
  cl <- fread(file.path(wdir, "ac_icam_clinical.csv"), skip = 1, check.names = FALSE)
  cl[, Patient_ID := as.character(Patient_ID)]
  dat <- list(rn_mat = rn_mat, rna_pid = rna_pid,
              m16 = m16, genus_keys = genus_keys, pid16 = pid16, t16 = t16,
              wg_mat = wg_mat, pidw = pidw, wsp_mat = wsp_mat, pidws = pidws, clin = cl)
  saveRDS(dat, ck_load)
  cat("data loaded: RNA", dim(rn_mat)[2], "| 16S", length(pid16), "(", sum(t16 == "Tumor"), "tumors ) | WGS genus", ncol(wg_mat), "| species", ncol(wsp_mat), "\n")
}

## ---------- 2. FOLR2+ ssGSEA评分（C2签名） ----------
ck_fol <- file.path(wdir, "M5b_folr2_score.rds")
if (file.exists(ck_fol)) {
  folr2 <- readRDS(ck_fol); cat("checkpoint: FOLR2+ score loaded\n")
} else {
  f2 <- fread(file.path(base, "03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"))
  sig <- f2[f2$p_val_adj < 0.01 & f2$avg_log2FC > 0.5, ]$gene
  vst2 <- dat$rn_mat[rowSums(dat$rn_mat > 1) > ncol(dat$rn_mat) * 0.1, ]
  gp <- list(FOLR2TAM = intersect(sig, rownames(vst2)))
  cat("C2 signature mapped genes:", gp$FOLR2TAM, "of", length(sig), "\n")
  par_gsva <- ssgseaParam(exprData = vst2, geneSets = gp)
  sc <- gsva(par_gsva)
  folr2 <- structure(as.numeric(sc[1, ]), names = colnames(sc))
  saveRDS(folr2, ck_fol)
  cat("FOLR2+ ssGSEA done:", length(folr2), "samples\n")
}
names(folr2) <- dat$rna_pid   # 按患者ID命名

## ---------- 3. D2：16S属水平 taxa vs FOLR2+评分（肿瘤样本，Spearman + BH） ----------
ck_d2 <- file.path(wdir, "M5b_d2_genus.rds")
if (file.exists(ck_d2)) {
  d2 <- readRDS(ck_d2); cat("checkpoint: D2 results loaded\n")
} else {
  it <- intersect(dat$pid16[dat$t16 == "Tumor"], names(folr2))
  cat("tumors with both 16S & RNA:", length(it), "\n")
  s16t <- which(dat$t16 == "Tumor")[match(it, dat$pid16[dat$t16 == "Tumor"])]
  m16t <- dat$m16[, s16t, drop = FALSE]   # 行=taxa，列=肿瘤样本
  gks <- dat$genus_keys                    # 行级属标签
  prev <- rowMeans(m16t > 0)
  uq_g <- unique(gks[!is.na(gks)])
  d2 <- rbindlist(lapply(uq_g, function(g) {
    rows <- which(gks == g)
    if (mean(prev[rows]) < 0.1) return(NULL)
    v <- colMeans(m16t[rows, , drop = FALSE])
    ct <- suppressWarnings(cor.test(v, folr2[it], method = "spearman"))
    data.frame(taxa = g, kingdom = "16S", n = length(it), prevalence = round(mean(v > 0), 3),
               median_relabund = round(median(v), 6),
               spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value)
  }))
  d2[, p_adj_BH := p.adjust(p, method = "BH")]
  setorder(d2, p_adj_BH)
  saveRDS(d2, ck_d2)
  cat("D2 genera tested:", nrow(d2), "| BH<0.05:", sum(d2$p_adj_BH < 0.05), "\n")
}
print(head(d2, 20))

## ---------- 3b. 敏感性：WGS MetaPhlAn2 种水平（167肿瘤） ----------
ck_d2s <- file.path(wdir, "M5b_d2_species.rds")
if (file.exists(ck_d2s)) {
  d2s <- readRDS(ck_d2s); cat("checkpoint: D2 species loaded\n")
} else {
  its <- intersect(dat$pidws, names(folr2))
  cat("tumors with both WGS-species & RNA:", length(its), "\n")
  mi <- match(its, dat$pidws); mst <- dat$wsp_mat[, mi, drop = FALSE]
  prev <- rowMeans(mst > 0)
  d2s <- rbindlist(lapply(which(prev >= 0.1), function(i) {
    ct <- suppressWarnings(cor.test(mst[i, ], folr2[its], method = "spearman"))
    data.frame(taxa = rownames(mst)[i], kingdom = "WGS_species", n = length(its),
               prevalence = round(prev[i], 3), median_relabund = round(median(mst[i, ]), 6),
               spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value)
  }))
  d2s[, p_adj_BH := p.adjust(p, method = "BH")]
  setorder(d2s, p_adj_BH)
  saveRDS(d2s, ck_d2s)
}
print(head(d2s, 15))

## ---------- 3c. 阴性对照：口腔共生属（预期无关联） ----------
oral <- c("Streptococcus", "Veillonella", "Granulicatella", "Rothia", "Actinomyces",
          "Haemophilus", "Neisseria", "Prevotella")
d2_oral <- d2[taxa %in% oral]
cat("oral commensal negative control:\n"); print(d2_oral)

## ---------- 4. E1 中介分析：X(属) → M(FOLR2+评分) → Y(OS) ----------
## 积-系数法 + bootstrap 1,000；Y=Cox(PH)；协变量=年龄/分期/性别
## a = lm(M ~ X + cov)；b = coxph(Surv ~ M + X + cov) 的 M 系数
## indirect = a*b（log-HR尺度）；proportion mediated = a*b / (a*b + b_X)
ck_e1 <- file.path(wdir, "M5b_e1_mediation.rds")
if (file.exists(ck_e1)) {
  e1 <- readRDS(ck_e1); cat("checkpoint: E1 mediation loaded\n")
} else {
  cl <- dat$clin
  it <- intersect(dat$pid16[dat$t16 == "Tumor"], names(folr2))
  s16t <- which(dat$t16 == "Tumor")[match(it, dat$pid16[dat$t16 == "Tumor"])]
  m16t <- dat$m16[, s16t, drop = FALSE]
  gks <- dat$genus_keys
  prev <- rowMeans(m16t > 0)
  cl_i <- cl[match(it, cl$Patient_ID), ]
  os_t <- as.numeric(cl_i$OS_Time); os_e <- as.integer(cl_i$OS_Status == "DECEASED")
  cov <- data.frame(age = as.numeric(cl_i$Age_at_dx),
                    stage = as.numeric(cl_i$AJCC_path_stage),
                    male = as.integer(cl_i$`Self-reported sex` == "MALE"))
  okc <- complete.cases(cov) & os_t > 0 & is.finite(os_t)
  cat("E1 analytic set:", sum(okc), "patients\n")
  run_med <- function(g) {
    rows <- which(gks == g)
    v <- colMeans(m16t[rows, okc, drop = FALSE])
    M <- as.numeric(folr2[it][okc]); X <- log10(v * 1e6 + 1)   # 相对丰度→log10(每百万)
    Yt <- os_t[okc]; Ye <- os_e[okc]; C <- cov[okc, ]
    ok <- is.finite(X) & is.finite(M)
    X <- X[ok]; M <- M[ok]; Yt <- Yt[ok]; Ye <- Ye[ok]; C <- C[ok, , drop = FALSE]
    a_fit <- lm(M ~ X + age + stage + male, data = data.frame(M, X, C))
    a <- unname(coef(a_fit)["X"]); sa <- summary(a_fit)$coefficients["X", "Pr(>|t|)"]
    dfa <- data.frame(M, X, C)
    b_fit <- coxph(Surv(Yt, Ye) ~ M + X + age + stage + male, data = dfa)
    b <- unname(coef(b_fit)["M"]); bX <- unname(coef(b_fit)["X"])
    p_m <- summary(b_fit)$coefficients["M", "Pr(>|z|)"]; p_x <- summary(b_fit)$coefficients["X", "Pr(>|z|)"]
    nb <- 1000
    boot <- matrix(NA_real_, nb, 2)
    n <- length(X)
    for (i in seq_len(nb)) {
      idx <- sample(n, replace = TRUE)
      af <- try(lm(M ~ X + age + stage + male, data = dfa[idx, ]), silent = TRUE)
      bf <- try(coxph(Surv(Yt, Ye) ~ M + X + age + stage + male, data = dfa[idx, ]), silent = TRUE)
      if (!inherits(af, "try-error") && !inherits(bf, "try-error")) {
        boot[i, 1] <- unname(coef(af)["X"])
        boot[i, 2] <- unname(coef(bf)["M"])
      }
    }
    ind <- a * b; ind_ci <- quantile(boot[, 1] * boot[, 2], c(0.025, 0.975), na.rm = TRUE)
    pm <- ind / (ind + bX)   # log-HR尺度上的近似比例中介
    data.frame(taxa = g, n = n, a = round(a, 4), p_a = signif(sa, 3),
               b_logHR = round(b, 4), p_M = signif(p_m, 3),
               indirect = round(ind, 5), ind_ci_lo = round(ind_ci[1], 5), ind_ci_hi = round(ind_ci[2], 5),
               direct_logHR = round(bX, 4), p_X = signif(p_x, 3),
               prop_mediated = round(pm, 4))
  }
  ## 中介候选：D2显著属（BH<0.05）+ 预注册机制候选属
  cand <- unique(c(d2[p_adj_BH < 0.05]$taxa,
                   intersect(c("Fusobacterium", "Faecalibacterium", "Roseburia", "Eubacterium",
                              "Bacteroides", "Bifidobacterium", "Collinsella",
                              "Ruminococcus", "Blautia", "Streptococcus"), unique(gks[!is.na(gks)]))))
  cat("mediation candidates:", paste(cand, collapse = ", "), "\n")
  e1 <- rbindlist(lapply(cand, run_med))
  saveRDS(e1, ck_e1)
}
cat("E1 mediation results:\n"); print(e1)

## ---------- 5. 丁酸产生属非线性检验（自然样条3节点，LRT） ----------
ck_nl <- file.path(wdir, "M5b_nonlinear.rds")
buty <- intersect(c("Faecalibacterium", "Roseburia", "Eubacterium", "Butyricicoccus",
                    "Anaerostipes", "Butyrivibrio"), unique(dat$genus_keys[!is.na(dat$genus_keys)]))
it <- intersect(dat$pid16[dat$t16 == "Tumor"], names(folr2))
s16t <- which(dat$t16 == "Tumor")[match(it, dat$pid16[dat$t16 == "Tumor"])]
m16t <- dat$m16[, s16t, drop = FALSE]
gks <- dat$genus_keys
cl_i <- dat$clin[match(it, dat$clin$Patient_ID), ]
os_t <- as.numeric(cl_i$OS_Time); os_e <- as.integer(cl_i$OS_Status == "DECEASED")
covf <- data.frame(age = as.numeric(cl_i$Age_at_dx), stage = as.numeric(cl_i$AJCC_path_stage),
                   male = as.integer(cl_i$`Self-reported sex` == "MALE"))
okc <- complete.cases(covf) & os_t > 0
nl <- rbindlist(lapply(buty, function(g) {
  rows <- which(gks == g)
  v <- log10(colMeans(m16t[rows, , drop = FALSE]) * 1e6 + 1)[okc]
  ok <- is.finite(v); M <- as.numeric(folr2[it][okc])[ok]
  Yt <- os_t[okc][ok]; Ye <- os_e[okc][ok]; vv <- v[ok]
  ct <- suppressWarnings(cor.test(vv, M, method = "spearman"))
  ## 样条需≥5个唯一值；不足则只报线性关联
  if (length(unique(vv)) < 5) {
    data.frame(taxa = g, n = sum(ok), spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value,
               lr_p_nonlinear = NA_real_)
  } else {
    dfn <- data.frame(M = M, X = vv, covf[okc, ][ok, , drop = FALSE])
    f_lin <- coxph(Surv(Yt, Ye) ~ M + ns(X, 1) + age + stage + male, data = dfn)
    pv <- tryCatch({
      f_nl  <- coxph(Surv(Yt, Ye) ~ M + ns(X, 3) + age + stage + male, data = dfn)
      lr <- anova(f_lin, f_nl)
      p0 <- lr[[ncol(lr)]][2]
      if (is.finite(p0)) signif(p0, 3) else NA_real_
    }, error = function(e) NA_real_)   # 样条节点重合（零膨胀分布）时放弃非线性检验
    data.frame(taxa = g, n = sum(ok), spearman_rho = round(unname(ct$estimate), 3), p = ct$p.value,
               lr_p_nonlinear = pv)
  }
}))
print(nl)

## ---------- 6. 输出 ----------
fwrite(d2, file.path(outdir, "M5b_D2_16S_genus_vs_folr2.csv"), row.names = FALSE)
fwrite(d2s, file.path(outdir, "M5b_D2b_WGS_species_vs_folr2.csv"), row.names = FALSE)
fwrite(d2_oral, file.path(outdir, "M5b_D2_oral_negative_control.csv"), row.names = FALSE)
fwrite(e1, file.path(outdir, "M5b_E1_mediation.csv"), row.names = FALSE)
fwrite(nl, file.path(outdir, "M5b_E1_butyrate_nonlinear.csv"), row.names = FALSE)
fwrite(data.frame(taxa = dat$genus_keys, sheet = "16S_relabund"), file.path(outdir, "M5b_taxa_key.csv"), row.names = FALSE)
write("M5b complete", file.path(outdir, ".done_m5b"))
cat("M5b complete\n")
