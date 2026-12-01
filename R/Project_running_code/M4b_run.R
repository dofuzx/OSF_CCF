# M4b_run.R — TME臂ML签名：FOLR2+评分+免疫特征预测2年OS/总生存
# TCGA嵌套CV；GSE39582外部验证（AUC/C-index/校准/DCA/KM/Cox）；seed 20261122
suppressMessages({library(glmnet); library(ranger); library(xgboost); library(pROC)
  library(survival); library(rms); library(dcurves); library(data.table); library(TCGAbiolinks)
  library(GEOquery)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M4_ml")
wdir   <- "/workspace/M4_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE); dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

## -- TCGA features --
vst <- readRDS("/workspace/M3_objects/tcga_vst.rds")
f2 <- fread(file.path(base, "03_outputs/M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"))
sig_genes <- f2[f2$p_val_adj < 0.01 & f2$avg_log2FC > 0.5, ]$gene
f2s <- fread(file.path(base, "03_outputs/M3_wgcna/M3a_tcga_folr2tam_score.csv"))
folr2 <- f2s$folr2tam_ssgsea; names(folr2) <- f2s$patient
me <- readRDS("/workspace/M3_objects/M3a_wgcna_fixed.rds")
MEs <- me$MEs  # colors
zmean <- function(genes, mat) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  rowMeans(scale(t(mat[g, , drop = FALSE])))   # 每样本：基因z均值
}
sets <- list(cytotox = c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion = c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             treg = c("FOXP3","IL2RA","CCR8"),
             cd8 = c("CD8A","CD8B"))
imm <- sapply(sets, function(g) zmean(g, vst))
rownames(imm) <- colnames(vst)
feats <- data.frame(folr2 = folr2[rownames(imm)],
                    ME_blue = MEs[rownames(imm), "blue"],
                    ME_turquoise = MEs[rownames(imm), "turquoise"],
                    imm[rownames(imm), , drop = FALSE])

## TCGA OS
clin <- as.data.frame(rbindlist(list(as.data.table(GDCquery_clinic("TCGA-COAD")),
                                     as.data.table(GDCquery_clinic("TCGA-READ"))), fill = TRUE))
i <- match(rownames(feats), clin$submitter_id)
os_time <- ifelse(!is.na(clin$days_to_death[i]) & clin$days_to_death[i] > 0,
                  clin$days_to_death[i], clin$days_to_last_follow_up[i])
os_event <- tolower(clin$vital_status[i]) == "dead"
stgc <- clin$ajcc_pathologic_stage[i]
rom <- sub("Stage ", "", stgc)
stage <- rep(NA_real_, nrow(feats))
stage[!is.na(stgc) & grepl("^I", rom)] <- 1
stage[!is.na(stgc) & grepl("^II", rom)] <- 2
stage[!is.na(stgc) & grepl("^III", rom)] <- 3
stage[!is.na(stgc) & grepl("^IV", rom)] <- 4
agec <- clin$age_at_index[i]
age <- suppressWarnings(as.numeric(sub(" days.*", "", agec)))
if (all(age > 400, na.rm = TRUE)) age <- age / 365.25
sex <- tolower(clin$sex_at_birth[i]) == "female"
feats$stage <- stage; feats$age <- age; feats$female <- as.numeric(sex)

## 2-year OS binary: dead<=730d=1, alive>730d=0; drop alive censored <730d
y2 <- rep(NA, nrow(feats))
y2[os_event & os_time <= 730] <- 1
y2[!os_event & os_time > 730] <- 0
cat("TCGA 2yr OS: cases", sum(y2 == 1, na.rm = TRUE), "controls", sum(y2 == 0, na.rm = TRUE),
    "excluded", sum(is.na(y2)), "\n")

X <- as.matrix(scale(feats))
dimnames(X) <- list(rownames(feats), colnames(feats))
X[!is.finite(X)] <- 0
ok <- !is.na(y2)
X2 <- X[ok, ]; y2v <- factor(y2[ok], levels = c(0, 1))

fit_pred <- function(model, Xtr, ytr, Xte) {
  if (model == "enet") {
    cv <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = 0.5, nfolds = 5)
    as.numeric(predict(cv, Xte, s = "lambda.min", type = "response"))
  } else if (model == "rf") {
    fit <- ranger(x = Xtr, y = ytr, probability = TRUE, num.trees = 500,
                  seed = 20261122, num.threads = 4)
    predict(fit, Xte)$predictions[, "1"]
  } else {
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "auc",
                                   eta = 0.05, max_depth = 2, subsample = 0.8),
                     xgb.DMatrix(Xtr, label = as.integer(ytr == "1")), nrounds = 200, verbose = 0)
    predict(fit, Xte)
  }
}
models <- c("enet", "rf", "xgb")
strata <- paste(feats$stage[ok], y2v)
folds <- sample(rep(1:10, length.out = sum(ok)))
for (s in unique(strata)) {idx <- which(strata == s); folds[idx] <- sample(rep(1:10, length.out = length(idx)))}
pred_cv <- do.call(rbind, lapply(models, function(m) do.call(rbind, lapply(1:10, function(k) {
  tr <- folds != k
  data.frame(model = m, fold = k, y = y2v[!tr], p = fit_pred(m, X2[tr, ], y2v[tr], X2[!tr, ]))
}))))
saveRDS(pred_cv, file.path(wdir, "M4b_pred_cv.rds"))
cv_auc <- do.call(rbind, lapply(split(pred_cv, pred_cv$model), function(z) {
  a <- as.numeric(pROC::roc(z$y, z$p, quiet = TRUE)$auc)
  b <- replicate(1000, {idx <- sample(nrow(z), replace = TRUE)
    as.numeric(pROC::roc(z$y[idx], z$p[idx], quiet = TRUE)$auc)})
  data.frame(model = z$model[1], auc_2yrOS = round(a, 3),
             ci_lo = round(quantile(b, 0.025), 3), ci_hi = round(quantile(b, 0.975), 3))
}))
print(cv_auc)
fwrite(cv_auc, file.path(outdir, "M4b_tme_nested_cv_auc.csv"), row.names = FALSE)

## C-index (Cox enet on full TCGA; survival outcome) --
sok <- !is.na(os_time[ok]) & os_time[ok] > 0
sobj <- data.frame(time = os_time[ok][sok], event = as.integer(os_event[ok][sok]),
                   X2[sok, , drop = FALSE], check.names = FALSE)
cv.c <- cv.glmnet(as.matrix(sobj[, -(1:2)]), Surv(sobj$time, sobj$event),
                  family = "cox", alpha = 0.5, nfolds = 5,
                  cox.ties = "breslow")
cidx <- as.numeric(survival::concordance(survival::coxph(
  Surv(time, event) ~ predict(cv.c, as.matrix(sobj[, -(1:2)]), s = "lambda.min"),
  data = sobj))["concordance"])
cat("TCGA C-index (enet-cox):", round(cidx, 3), "\n")

## -- external validation: GSE39582 --
d <- readRDS("/mnt/shared-workspace/M3_objects/GSE39582_es.rds")
em <- d$expr; pd <- d$pdata
gpl <- getGEO("GPL570", destdir = wdir)
gpld <- as.data.frame(Table(gpl))
sy <- gpld$`Gene Symbol`; names(sy) <- gpld$ID
sy <- sy[rownames(em)]
okp <- !is.na(sy) & sy != ""
em <- em[okp, ]; sy <- sy[okp]
mo <- order(-rowMeans(em)); em <- em[mo, ]; sy <- sy[mo]
em <- em[!duplicated(sy), ]; rownames(em) <- sy[!duplicated(sy)]
f2b <- fread(file.path(base, "03_outputs/M3_wgcna/M3b_gse39582_folr2tam_score.csv"))
folr2e <- f2b$folr2tam_ssgsea; names(folr2e) <- f2b$sample
# align sample names: pData rownames vs colnames(em)
pd <- pd[match(colnames(em), rownames(pd)), ]
getch <- function(p, key) sub(paste0("^", key, ": "), "", as.character(p))
imm_e <- sapply(sets, function(g) zmean(g, em))
f_ext <- data.frame(
  folr2 = folr2e[colnames(em)],
  ME_blue = NA, ME_turquoise = NA,   # 模块 Eigengene 只在TCGA定义；外部用hub基因均值近似
  imm_e[colnames(em), , drop = FALSE],
  stage = suppressWarnings(as.numeric(getch(pd$characteristics_ch1.4, "tnm.stage"))),
  age = suppressWarnings(as.numeric(sub(".*: ", "", pd[["age.at.diagnosis (year):ch1"]]))),
  female = as.numeric(tolower(getch(pd$characteristics_ch1.2, "Sex")) == "female"))
# blue/turquoise 模块活性：top20 hub基因均值z
hub <- fread(file.path(base, "03_outputs/M3_wgcna/M3a_hub_genes.csv"))
for (md in c("blue", "turquoise")) {
  g <- intersect(hub$gene[hub$module == md], rownames(em))
  f_ext[[paste0("ME_", md)]] <- rowMeans(scale(t(em[g, , drop = FALSE])))
}
Xe <- as.matrix(scale(f_ext)); Xe[!is.finite(Xe)] <- 0
dimnames(Xe) <- list(colnames(em), colnames(f_ext))
common <- intersect(colnames(X2), colnames(Xe))
cat("common features:", length(common), "\n")
cvf <- cv.glmnet(X2, y2v, family = "binomial", alpha = 0.5, nfolds = 10)
pe <- as.numeric(predict(cvf, Xe[, common], s = "lambda.min", type = "response"))
osm <- suppressWarnings(as.numeric(getch(pd$`os.delay (months):ch1`, "os.delay (months)")))
ose <- suppressWarnings(as.numeric(getch(pd$`os.event:ch1`, "os.event")))
y2e <- rep(NA, length(pe)); y2e[ose == 1 & osm <= 24] <- 1
y2e[ose == 0 & osm > 24] <- 0
oke <- !is.na(y2e)
auc_ext <- as.numeric(pROC::roc(y2e[oke], pe[oke], quiet = TRUE)$auc)
cidx_ext <- as.numeric(survival::concordance(survival::coxph(
  Surv(osm[oke], ose[oke]) ~ pe[oke]))["concordance"])
# calibration slope
cal <- lm(y2e[oke] ~ pe[oke])
slope <- coef(cal)[2]
# DCA at 2-year horizon via net benefit with binary outcome
# DCA: net benefit手算（阈值5%-50%）
tt <- seq(0.05, 0.5, 0.05)
nb <- sapply(tt, function(t0) {
  mean((pe[oke] >= t0) & (y2e[oke] == 1)) / length(pe[oke]) -
    mean((pe[oke] >= t0) & (y2e[oke] == 0)) / length(pe[oke]) * (t0 / (1 - t0))
})
dca_tab <- data.frame(threshold = tt, net_benefit = round(nb, 4))
fwrite(dca_tab, file.path(outdir, "M4b_gse39582_dca.csv"), row.names = FALSE)
res_ext <- data.frame(auc_2yrOS_ext = round(auc_ext, 3), cindex_ext = round(cidx_ext, 3),
                      calibration_slope = round(slope, 3))
print(res_ext)
fwrite(res_ext, file.path(outdir, "M4b_external_validation.csv"), row.names = FALSE)
fwrite(data.frame(sample = colnames(em)[oke], pred = pe[oke], y2 = y2e[oke],
                  os_months = osm[oke], os_event = ose[oke]),
       file.path(outdir, "M4b_gse39582_predictions.csv"), row.names = FALSE)

## KM median split (TCGA) + Cox covariates --
sc_tr <- as.numeric(predict(cvf, X2, s = "lambda.min", type = "response"))
med <- median(sc_tr)
km <- survival::survdiff(Surv(os_time[ok][sok], os_event[ok][sok]) ~ I(sc_tr[sok] > med))
p_logrank <- 1 - pchisq(km$chisq, 1)
cx <- survival::coxph(Surv(os_time[ok][sok], os_event[ok][sok]) ~ sc_tr[sok] + age[ok][sok] + stage[ok][sok] + feats$female[ok][sok])
sx <- summary(cx)
res_surv <- data.frame(logrank_p_2yrsplit = signif(p_logrank, 3),
                       cox_hr_score = round(sx$conf.int["sc_tr[sok]", "exp(coef)"], 3),
                       cox_p_score = signif(sx$coefficients["sc_tr[sok]", "Pr(>|z|)"], 3))
print(res_surv)
fwrite(res_surv, file.path(outdir, "M4b_tcgaa_survival.csv"), row.names = FALSE)
write("M4b complete", file.path(outdir, ".done_m4b"))
cat("M4b complete\n")
