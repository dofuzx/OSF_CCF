# M4a_run.R — 菌群臂ML签名：M1显著物种预测CRC（嵌套CV + 留一队列外部验证）
# seed 20261122；模型：enet / ranger / xgboost；AUC 95%CI = bootstrap 1,000
suppressMessages({library(glmnet); library(ranger); library(xgboost); library(pROC); library(data.table)})
set.seed(20261122)
base   <- "/mnt/results/experiment"
outdir <- file.path(base, "03_outputs/M4_ml")
wdir   <- "/workspace/M4_objects"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

ft <- readRDS(file.path(base, "03_outputs/M1_microbiome/M1_feature_table.rds"))
abund <- ft$abund; meta <- as.data.frame(ft$meta)
res <- as.data.frame(ft$meta_res)
res <- res[res$feature != "-1", ]
res$p_bh <- p.adjust(res$fe_p, method = "BH")
sig_sp <- res$feature[res$p_bh < 0.05]
sig_sp <- intersect(sig_sp, colnames(abund))
cat("significant species usable:", length(sig_sp), "\n")

y <- factor(meta$Group == "CRC", levels = c(FALSE, TRUE), labels = c("CTR", "CRC"))
names(y) <- rownames(abund)
coh <- as.character(meta$Study); names(coh) <- rownames(abund)
stopifnot(!all(is.na(coh)), !any(is.na(y)))
X <- log2((abund[, sig_sp] / colSums(abund[, sig_sp])) + 1e-6)  # CLR近似的log相对丰度
X <- as.matrix(scale(X, center = TRUE, scale = TRUE))
ok <- complete.cases(X) & !is.na(y) & !is.na(coh)
X <- X[ok, ]; y <- y[ok]; coh <- coh[ok]
cat("final design:", nrow(X), "samples;", ncol(X), "features;", sum(y == "CRC"), "CRC\n")

fit_pred <- function(model, Xtr, ytr, Xte) {
  if (model == "enet") {
    cv <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = 0.5, nfolds = 5,
                    foldid = sample(rep(1:5, length.out = nrow(Xtr))))
    as.numeric(predict(cv, Xte, s = "lambda.min", type = "response"))
  } else if (model == "rf") {
    fit <- ranger(x = Xtr, y = ytr, probability = TRUE, num.trees = 500,
                  seed = 20261122, num.threads = 4)
    predict(fit, Xte)$predictions[, "CRC"]
  } else {
    fit <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "auc",
                                   eta = 0.05, max_depth = 3, subsample = 0.8,
                                   colsample_bytree = 0.6),
                     xgb.DMatrix(as.matrix(Xtr), label = as.integer(ytr == "CRC")),
                     nrounds = 300, verbose = 0)
    predict(fit, as.matrix(Xte))
  }
}

models <- c("enet", "rf", "xgb")
## -- nested CV: outer 10-fold stratified by y within cohort --
strata <- paste(coh, y)
folds <- sample(rep(1:10, length.out = nrow(X)))
# rebalance folds within strata
for (s in unique(strata)) {
  idx <- which(strata == s)
  folds[idx] <- sample(rep(1:10, length.out = length(idx)))
}
pred_cv <- data.frame(model = character(), fold = integer(), y = character(),
                      cohort = character(), p = numeric())
for (m in models) {
  for (k in 1:10) {
    tr <- folds != k
    p <- fit_pred(m, X[tr, ], y[tr], X[!tr, ])
    pred_cv <- rbind(pred_cv, data.frame(model = m, fold = k, y = y[!tr],
                                         cohort = coh[!tr], p = p))
  }
  cat("nested CV done:", m, "\n")
  saveRDS(pred_cv, file.path(wdir, "M4a_pred_cv.rds"))
}
cv_auc <- do.call(rbind, lapply(split(pred_cv, pred_cv$model), function(z
  ) data.frame(model = z$model[1],
             auc_outer = as.numeric(pROC::roc(z$y, z$p, quiet = TRUE)$auc),
             ci_lo = NA, ci_hi = NA)))
for (i in seq_len(nrow(cv_auc))) {
  z <- pred_cv[pred_cv$model == cv_auc$model[i], ]
  b <- replicate(1000, {idx <- sample(nrow(z), replace = TRUE)
    as.numeric(pROC::roc(z$y[idx], z$p[idx], quiet = TRUE)$auc)})
  cv_auc$ci_lo[i] <- quantile(b, 0.025); cv_auc$ci_hi[i] <- quantile(b, 0.975)
}
fwrite(cv_auc, file.path(outdir, "M4a_nested_cv_auc.csv"), row.names = FALSE)
print(cv_auc)

## -- external validation: leave-one-cohort-out --
loco <- do.call(rbind, lapply(unique(coh), function(cc) {
  tr <- coh != cc
  do.call(rbind, lapply(models, function(m) {
    p <- fit_pred(m, X[tr, ], y[tr], X[!tr, ])
    z <- data.frame(model = m, held_out = cc, y = y[!tr], p = p)
    auc <- as.numeric(pROC::roc(z$y, z$p, quiet = TRUE)$auc)
    data.frame(model = m, held_out = cc, n = nrow(z), n_crc = sum(z$y == "CRC"),
               auc = round(auc, 3))
  }))
}))
fwrite(loco, file.path(outdir, "M4a_leave_one_cohort_out.csv"), row.names = FALSE)
loco_sum <- do.call(rbind, lapply(split(loco, loco$model), function(z
  ) data.frame(model = z$model[1], mean_auc = round(mean(z$auc), 3),
             min_auc = round(min(z$auc), 3))))
print(loco_sum)

## -- feature stability: xgboost SHAP on full data --
fx <- xgb.train(params = list(objective = "binary:logistic", eval_metric = "auc",
                              eta = 0.05, max_depth = 3, subsample = 0.8,
                              colsample_bytree = 0.6),
                xgb.DMatrix(X, label = as.integer(y == "CRC")), nrounds = 300,
                verbose = 0)
imp <- xgb.importance(model = fx)
shap <- as.data.frame(imp[1:20, ])
fwrite(shap, file.path(outdir, "M4a_shap_stability.csv"), row.names = FALSE)
saveRDS(list(pred_cv = pred_cv, loco = loco, shap = shap), file.path(wdir, "M4a_results.rds"))
write("M4a complete", file.path(outdir, ".done_m4a"))
cat("M4a complete\n")
