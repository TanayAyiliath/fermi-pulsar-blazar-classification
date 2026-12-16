# DSAI 5103 final project: pulsar vs blazar classification, Fermi-LAT 4FGL-DR4
# Final analysis. Put this file and gll_psc_v35.fit in one folder, set that
# folder as the working directory, then click Source.
# All outputs go to the "out_final" folder. Run time: roughly 30-90 minutes.
#
# Changes from draft_analysis.R:
#   - rare missing-value flags (< 1% of training rows) are dropped, PCA rerun
#   - nested CV: outer 5-fold x 3 repeats, inner 3-fold picks tuning by PR-AUC
#   - robustness reruns: no brightness, no BCU, no flagged sources, class weights
#   - permutation importance and missed-pulsar analysis
#   - cut-off where out-of-fold precision reaches 0.80, plus top-N capacity table
#   - final model scores unassociated sources, Mahalanobis out-of-distribution flag
#   - fixed class colours in all figures

pkgs <- c("FITSio", "ggplot2", "glmnet", "earth", "ranger", "xgboost", "e1071")
new <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (exists("cat_df")) new <- setdiff(new, "FITSio")
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(ggplot2); library(glmnet); library(earth); library(ranger); library(e1071)
})
has_xgb <- requireNamespace("xgboost", quietly = TRUE)

# Settings --------------------------------------------------------------------
SEED      <- 5103
R_REPS    <- 3      # outer CV repeats
K_OUT     <- 5      # outer folds
K_IN      <- 3      # inner folds for tuning
MIN_FLAG  <- 0.01   # keep a missing flag only if >= 1% of training rows are missing
PREC_GOAL <- 0.80   # follow-up cut-off: precision target on out-of-fold predictions
OOD_PCT   <- 0.99   # Mahalanobis percentile of labelled sources for OOD flag
CAPACITY  <- c(25, 50, 100, 200)   # follow-up list sizes to report
OUT       <- "out_final"

dir.create(OUT, showWarnings = FALSE)
set.seed(SEED)
COLS <- c(blazar = "#1f77b4", pulsar = "#d62728", unassociated = "grey50")
t0 <- Sys.time()

# 1. Read catalog -------------------------------------------------------------
need <- c("Source_Name", "RAJ2000", "DEJ2000", "GLON", "GLAT", "CLASS1", "Flags",
          "PL_Index", "LP_Index", "LP_beta", "LP_SigCurv", "Signif_Avg",
          "Flux1000", "Energy_Flux100", "Variability_Index", "Frac_Variability",
          "nuFnu_Band")
if (!exists("cat_df")) {
  fit <- FITSio::readFITS("gll_psc_v35.fit", hdu = 1)
  names(fit$col) <- trimws(fit$colNames)
  stopifnot(all(need %in% names(fit$col)))
  cat_df <- fit$col[need]
}
nu <- as.matrix(cat_df$nuFnu_Band)
n <- length(cat_df$CLASS1)
stopifnot(nrow(nu) == n, ncol(nu) == 8)

# 2. Labels -------------------------------------------------------------------
cls <- tolower(trimws(cat_df$CLASS1))
group <- rep("other", n)
group[cls %in% c("psr", "msp")] <- "pulsar"
group[cls %in% c("bll", "fsrq", "bcu")] <- "blazar"
group[cls == ""] <- "unassociated"
flagged <- as.numeric(cat_df$Flags) != 0
info <- data.frame(Source_Name = trimws(cat_df$Source_Name), CLASS1 = cls,
                   RA = as.numeric(cat_df$RAJ2000), Dec = as.numeric(cat_df$DEJ2000),
                   GLON = as.numeric(cat_df$GLON), GLAT = as.numeric(cat_df$GLAT),
                   Flags = as.numeric(cat_df$Flags))

# 3. Features -----------------------------------------------------------------
# Left out on purpose:
#   SpectrumType, PLEC_*      model choice may reveal the class
#   names, ASSOC*, CLASS2     reveal the label
#   Pivot_Energy              depends on the fitted spectral model
#   position, Flags           selection effects, used only in EDA and checks
safe_log <- function(x) { x <- as.numeric(x); x[!is.finite(x) | x <= 0] <- NA; log10(x) }
num <- function(x) { x <- as.numeric(x); x[!is.finite(x)] <- NA; x }
X <- data.frame(
  PL_Index = num(cat_df$PL_Index),
  LP_Index = num(cat_df$LP_Index),
  LP_beta = num(cat_df$LP_beta),
  log_LP_SigCurv = safe_log(cat_df$LP_SigCurv),
  log_Signif = safe_log(cat_df$Signif_Avg),
  log_Flux1000 = safe_log(cat_df$Flux1000),
  log_EnergyFlux = safe_log(cat_df$Energy_Flux100),
  log_VarIndex = safe_log(cat_df$Variability_Index),
  FracVar = num(cat_df$Frac_Variability)
)
for (i in 1:7) {   # hardness ratios between neighbouring energy bands
  a <- num(nu[, i]); b <- num(nu[, i + 1]); s <- a + b
  X[[paste0("HR", i, i + 1)]] <- ifelse(!is.na(s) & s > 0, (b - a) / s, NA)
}
BRIGHT <- c("log_Signif", "log_Flux1000", "log_EnergyFlux")

lab <- group %in% c("pulsar", "blazar")
unas <- group == "unassociated"

# 4. Data quality and shift ---------------------------------------------------
quality <- function(d) do.call(rbind, lapply(names(d), function(v) {
  x <- d[[v]]; q <- quantile(x, c(0, .25, .5, .75, 1), na.rm = TRUE)
  o <- x[!is.na(x)]; z <- (o - mean(o)) / sd(o)
  data.frame(variable = v, n = length(o), pct_missing = 100 * mean(is.na(x)),
             mean = mean(o), sd = sd(o), min = q[1], q25 = q[2], median = q[3],
             q75 = q[4], max = q[5], skew = mean(z^3),
             pct_iqr_outlier = 100 * mean(o < q[2] - 1.5 * (q[4] - q[2]) |
                                            o > q[4] + 1.5 * (q[4] - q[2])))
}))
write.csv(quality(X[lab, ]), file.path(OUT, "quality_labelled.csv"), row.names = FALSE)
write.csv(quality(X[unas, ]), file.path(OUT, "quality_unassoc.csv"), row.names = FALSE)
write.csv(as.data.frame(table(CLASS1 = cls, group = group)),
          file.path(OUT, "class_counts.csv"), row.names = FALSE)
shift <- do.call(rbind, lapply(names(X), function(v) {
  a <- X[lab, v]; b <- X[unas, v]
  data.frame(variable = v, labelled_mean = mean(a, na.rm = TRUE),
             unassoc_mean = mean(b, na.rm = TRUE),
             smd = (mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE)) /
               sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2))
}))
write.csv(shift[order(-abs(shift$smd)), ], file.path(OUT, "shift_unassoc.csv"), row.names = FALSE)
write.csv(data.frame(group = c("pulsar", "blazar", "unassociated"),
                     n = c(sum(group == "pulsar"), sum(group == "blazar"), sum(unas)),
                     n_flagged = c(sum(flagged & group == "pulsar"),
                                   sum(flagged & group == "blazar"), sum(flagged & unas))),
          file.path(OUT, "flag_counts.csv"), row.names = FALSE)

# 5. Exploratory plots (fixed colours) ----------------------------------------
save_fig <- function(name, p, w = 6.5, h = 4)
  ggsave(file.path(OUT, name), p, width = w, height = h, dpi = 300, bg = "white")
th <- theme_minimal(base_size = 11)
sc_col <- scale_colour_manual(values = COLS)
D <- cbind(X, group = group, GLAT = info$GLAT)
DL <- D[lab, ]; D3 <- D[group != "other", ]

save_fig("fig1_counts.png", ggplot(data.frame(group), aes(group, fill = group)) + geom_bar() +
           scale_fill_manual(values = c(COLS, other = "grey80"), guide = "none") +
           labs(x = NULL, y = "Sources") + th)
vars <- c("LP_beta", "log_VarIndex", "LP_Index", "log_EnergyFlux")
long <- do.call(rbind, lapply(vars, function(v)
  data.frame(variable = v, value = D3[[v]], group = D3$group)))
save_fig("fig2_densities.png", ggplot(long, aes(value, colour = group)) +
           geom_density(na.rm = TRUE) + facet_wrap(~variable, scales = "free") + sc_col +
           labs(x = NULL, y = "Density", colour = NULL) + th, 6.5, 5)
save_fig("fig3_curv_var.png", ggplot(DL, aes(log_VarIndex, LP_beta, colour = group)) +
           geom_point(alpha = .4, size = .8, na.rm = TRUE) + sc_col +
           labs(x = "log10 variability index", y = "Log-parabola curvature (beta)", colour = NULL) + th)
cm <- cor(X[lab, ], use = "pairwise.complete.obs")
save_fig("fig4_correlation.png", ggplot(as.data.frame(as.table(cm)), aes(Var1, Var2, fill = Freq)) +
           geom_tile() + scale_fill_gradient2(limits = c(-1, 1)) +
           labs(x = NULL, y = NULL, fill = "r") + th +
           theme(axis.text.x = element_text(angle = 90, hjust = 1)), 6.5, 5.5)
save_fig("fig5_latitude.png", ggplot(D3, aes(abs(GLAT), colour = group)) + geom_density() + sc_col +
           labs(x = "Absolute Galactic latitude (deg)", y = "Density", colour = NULL) + th)

# 6. Preprocessing (learned on training data only) ----------------------------
# Median imputation, 0.5-99.5% clipping, centring and scaling.
# Missing flags only for variables with >= MIN_FLAG missing in training data,
# and duplicate flags (same rows missing) are kept once.
prep_fit <- function(tr) {
  med <- sapply(tr, median, na.rm = TRUE)
  lo <- sapply(tr, function(x) unname(quantile(x, .005, na.rm = TRUE)))
  hi <- sapply(tr, function(x) unname(quantile(x, .995, na.rm = TRUE)))
  miss <- names(tr)[colMeans(is.na(tr)) >= MIN_FLAG]
  if (length(miss) > 1) {
    pat <- sapply(miss, function(v) paste(which(is.na(tr[[v]])), collapse = ","))
    miss <- miss[!duplicated(pat)]
  }
  p <- list(med = med, lo = lo, hi = hi, miss = miss)
  m <- prep_raw(p, tr)
  p$center <- colMeans(m); p$scale <- apply(m, 2, sd); p$scale[p$scale == 0] <- 1
  p
}
prep_raw <- function(p, d) {
  flags <- vapply(p$miss, function(v) as.numeric(is.na(d[[v]])), numeric(nrow(d)))
  for (v in names(d)) {
    x <- d[[v]]; x[is.na(x)] <- p$med[[v]]
    d[[v]] <- pmin(pmax(x, p$lo[[v]]), p$hi[[v]])
  }
  m <- as.matrix(d)
  if (length(p$miss)) {
    flags <- matrix(flags, nrow = nrow(m), dimnames = list(NULL, paste0("NA_", p$miss)))
    m <- cbind(m, flags)
  }
  m
}
prep_apply <- function(p, d) scale(prep_raw(p, d), p$center, p$scale)

# 7. PCA on labelled sources (exploration only) -------------------------------
pp_all <- prep_fit(X[lab, ])
pm <- prep_apply(pp_all, X[lab, ])
pc <- prcomp(pm)
ve <- pc$sdev^2 / sum(pc$sdev^2)
write.csv(data.frame(PC = seq_along(ve), var = ve, cumulative = cumsum(ve)),
          file.path(OUT, "pca_variance.csv"), row.names = FALSE)
write.csv(pc$rotation[, 1:4], file.path(OUT, "pca_loadings.csv"))
save_fig("fig6_pca.png", ggplot(data.frame(pc$x[, 1:2], group = group[lab]),
                                aes(PC1, PC2, colour = group)) +
           geom_point(alpha = .4, size = .8) + sc_col +
           labs(x = sprintf("PC1 (%.1f%%)", 100 * ve[1]), y = sprintf("PC2 (%.1f%%)", 100 * ve[2]),
                colour = NULL) + th)

# 8. Metrics ------------------------------------------------------------------
pr_points <- function(y, p) {
  o <- order(p, decreasing = TRUE); y <- y[o]; p <- p[o]
  keep <- !duplicated(p, fromLast = TRUE)   # handles tied scores
  data.frame(threshold = p[keep], n_selected = seq_along(y)[keep],
             recall = (cumsum(y) / sum(y))[keep], precision = (cumsum(y) / seq_along(y))[keep])
}
ap <- function(y, p) { pr <- pr_points(y, p); sum(diff(c(0, pr$recall)) * pr$precision) }
metrics <- function(y, p, cut = .5) {
  n1 <- sum(y); n0 <- sum(1 - y); yh <- p >= cut
  c(PR_AUC = ap(y, p),
    ROC_AUC = (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0),
    Brier = mean((p - y)^2),
    Recall = sum(yh & y == 1) / n1,
    Precision = if (any(yh)) sum(yh & y == 1) / sum(yh) else NA)
}
strat_folds <- function(y, K) {
  f <- integer(length(y))
  for (c0 in 0:1) { i <- which(y == c0); f[i] <- sample(rep_len(1:K, length(i))) }
  f
}
class_w <- function(y) ifelse(y == 1, .5 / mean(y), .5 / mean(1 - y))  # equal class totals

# 9. Models and tuning grids --------------------------------------------------
# fit(a, y, par, w, final) returns a function that scores a new matrix.
# final = FALSE is used inside the inner tuning loop (SVM then skips Platt scaling
# and returns decision values, which give the same ranking and PR-AUC).
models <- list(
  Logistic = list(grid = NULL, fit = function(a, y, par, w = NULL, final = TRUE) {
    f <- suppressWarnings(glm(y ~ ., data = data.frame(a, y = y), family = binomial, weights = w))
    function(b) suppressWarnings(predict(f, data.frame(b), type = "response"))
  }),
  ElasticNet = list(grid = expand.grid(alpha = c(0, .25, .5, .75, 1)),
    fit = function(a, y, par, w = NULL, final = TRUE) {
      f <- cv.glmnet(a, y, family = "binomial", alpha = par$alpha, nfolds = 5, weights = w)
      function(b) predict(f, b, s = "lambda.min", type = "response")[, 1]
    }),
  MARS = list(grid = expand.grid(degree = 1:2, nprune = c(5, 10, 15, 20)),
    fit = function(a, y, par, w = NULL, final = TRUE) {
      f <- earth(a, y, degree = par$degree, nprune = par$nprune, weights = w,
                 glm = list(family = binomial))
      function(b) predict(f, b, type = "response")[, 1]
    }),
  RandomForest = list(grid = expand.grid(mtry = c(2, 4, 6, 8), min.node.size = c(1, 5, 10)),
    fit = function(a, y, par, w = NULL, final = TRUE) {
      f <- ranger(x = as.data.frame(a), y = factor(y, 0:1), probability = TRUE,
                  num.trees = 500, mtry = min(par$mtry, ncol(a)),
                  min.node.size = par$min.node.size, case.weights = w,
                  seed = sample.int(1e6, 1))
      function(b) predict(f, as.data.frame(b))$predictions[, "1"]
    }),
  SVM_RBF = list(grid = expand.grid(cost = c(.1, 1, 10, 100), gamma = c(.01, .05, .1)),
    fit = function(a, y, par, w = NULL, final = TRUE) {
      cw <- if (is.null(w)) NULL else c("0" = .5 / mean(1 - y), "1" = .5 / mean(y))
      f <- svm(a, factor(y, 0:1), kernel = "radial", cost = par$cost, gamma = par$gamma,
               probability = final, scale = FALSE, class.weights = cw)
      if (final) function(b) attr(predict(f, b, probability = TRUE), "probabilities")[, "1"]
      else function(b) {
        dv <- attr(predict(f, b, decision.values = TRUE), "decision.values")
        if (colnames(dv)[1] == "1/0") dv[, 1] else -dv[, 1]
      }
    })
)
if (has_xgb) models$XGBoost <- list(
  grid = expand.grid(max_depth = c(2, 3, 4, 6), eta = c(.03, .1), nrounds = c(200, 500)),
  fit = function(a, y, par, w = NULL, final = TRUE) {
    f <- xgboost::xgb.train(
      params = list(objective = "binary:logistic", max_depth = par$max_depth, eta = par$eta,
                    subsample = .8, colsample_bytree = .8, nthread = 1,
                    seed = sample.int(1e6, 1)),
      data = xgboost::xgb.DMatrix(a, label = y, weight = w), nrounds = par$nrounds)
    function(b) predict(f, xgboost::xgb.DMatrix(b))
  })

# Inner-CV tuning, then refit on the whole training set.
# Returns the chosen setting and a function that scores raw (unprocessed) data.
tune_fit <- function(spec, Xtr, ytr, weighted = FALSE) {
  g <- spec$grid
  wfun <- function(yy) if (weighted) class_w(yy) else NULL
  if (is.null(g)) par <- list() else if (nrow(g) == 1) par <- as.list(g[1, , drop = FALSE]) else {
    f <- strat_folds(ytr, K_IN)
    sc <- matrix(NA_real_, nrow(g), K_IN)
    for (k in 1:K_IN) {
      tr <- f != k
      p <- prep_fit(Xtr[tr, , drop = FALSE])
      a <- prep_apply(p, Xtr[tr, , drop = FALSE]); b <- prep_apply(p, Xtr[!tr, , drop = FALSE])
      for (j in seq_len(nrow(g))) {
        s <- tryCatch(spec$fit(a, ytr[tr], as.list(g[j, , drop = FALSE]), wfun(ytr[tr]),
                               final = FALSE)(b), error = function(e) NULL)
        if (!is.null(s)) sc[j, k] <- ap(ytr[!tr], as.numeric(s))
      }
    }
    par <- as.list(g[which.max(rowMeans(sc)), , drop = FALSE])
  }
  p <- prep_fit(Xtr)
  m <- spec$fit(prep_apply(p, Xtr), ytr, par, wfun(ytr), final = TRUE)
  list(par = par, predict = function(Xnew) as.numeric(m(prep_apply(p, Xnew))))
}

# 10. Nested repeated CV ------------------------------------------------------
# Outer folds depend only on the seed and the rows used, so all models share them.
run_cv <- function(Xd, yd, mnames, label, weighted = FALSE, keep_fits = FALSE) {
  set.seed(SEED)
  folds <- lapply(1:R_REPS, function(r) strat_folds(yd, K_OUT))
  oof <- lapply(setNames(mnames, mnames), function(m) matrix(NA_real_, length(yd), R_REPS))
  res <- list(); pars <- list(); fits <- list()
  for (r in 1:R_REPS) for (k in 1:K_OUT) {
    te <- folds[[r]] == k
    for (m in mnames) {
      tf <- tune_fit(models[[m]], Xd[!te, , drop = FALSE], yd[!te], weighted)
      pred <- tf$predict(Xd[te, , drop = FALSE])
      oof[[m]][te, r] <- pred
      res[[length(res) + 1]] <- data.frame(check = label, model = m, rep = r, fold = k,
                                           t(metrics(yd[te], pred)))
      if (length(tf$par))
        pars[[length(pars) + 1]] <- data.frame(check = label, model = m, rep = r, fold = k,
                                               setting = paste(names(tf$par), unlist(tf$par),
                                                               sep = "=", collapse = ", "))
      if (keep_fits && r == 1) fits[[m]][[k]] <- tf
    }
    message(sprintf("[%s] repeat %d fold %d done (%.1f min)", label, r, k,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  res <- do.call(rbind, res)
  mc <- c("PR_AUC", "ROC_AUC", "Brier", "Recall", "Precision")
  summ <- merge(aggregate(res[mc], list(model = res$model), mean, na.rm = TRUE),
                aggregate(res[mc], list(model = res$model), sd, na.rm = TRUE),
                by = "model", suffixes = c("", "_sd"))
  summ <- cbind(check = label, n_pulsar = sum(yd), n_blazar = sum(1 - yd),
                baseline_PR_AUC = mean(yd), summ[order(-summ$PR_AUC), ])
  list(res = res, summ = summ, oof = oof, folds = folds, fits = fits,
       pars = if (length(pars)) do.call(rbind, pars) else NULL)
}

XL <- X[lab, ]; y <- as.integer(group[lab] == "pulsar"); infoL <- info[lab, ]
main <- run_cv(XL, y, names(models), "main", keep_fits = TRUE)
write.csv(main$res, file.path(OUT, "cv_folds.csv"), row.names = FALSE)
write.csv(main$summ, file.path(OUT, "cv_summary.csv"), row.names = FALSE)
write.csv(main$pars, file.path(OUT, "tuning_choices.csv"), row.names = FALSE)
tc <- as.data.frame(table(model = main$pars$model, setting = main$pars$setting))
tc <- tc[tc$Freq > 0, ]
write.csv(tc[order(tc$model, -tc$Freq), ], file.path(OUT, "tuning_choice_counts.csv"), row.names = FALSE)
best <- main$summ$model[1]
message("Best model: ", best)

# PR curves, calibration, confusion (out-of-fold, averaged over repeats)
avg <- sapply(main$oof, rowMeans)
prd <- do.call(rbind, lapply(colnames(avg), function(m)
  data.frame(model = m, pr_points(y, avg[, m]))))
save_fig("fig7_pr.png", ggplot(prd, aes(recall, precision, colour = model)) + geom_line() +
           geom_hline(yintercept = mean(y), linetype = 2) +
           labs(x = "Recall", y = "Precision", colour = NULL) + th)
pb <- avg[, best]
bins <- cut(pb, seq(0, 1, .1), include.lowest = TRUE)
calib <- data.frame(bin = levels(bins), predicted = as.numeric(tapply(pb, bins, mean)),
                    observed = as.numeric(tapply(y, bins, mean)), n = as.numeric(table(bins)))
write.csv(calib, file.path(OUT, "calibration.csv"), row.names = FALSE)
save_fig("fig8_calibration.png", ggplot(na.omit(calib), aes(predicted, observed)) +
           geom_abline(linetype = 2) + geom_point(aes(size = n)) + geom_line() +
           coord_equal(xlim = 0:1, ylim = 0:1) +
           labs(x = "Mean predicted probability", y = "Observed pulsar fraction") + th)
conf <- table(actual = y, predicted = factor(as.integer(pb >= .5), 0:1))
write.csv(as.data.frame(conf), file.path(OUT, "confusion_best.csv"), row.names = FALSE)
brier_const <- mean((mean(y) - y)^2)

# 11. Robustness reruns (best model and logistic baseline) -------------------
cmp <- unique(c(best, "Logistic"))
nb <- !(infoL$CLASS1 == "bcu")
nf <- !flagged[lab]
rob <- list(
  run_cv(XL[, setdiff(names(XL), BRIGHT)], y, cmp, "a_no_brightness"),
  run_cv(XL[nb, ], y[nb], cmp, "b_no_bcu"),
  run_cv(XL[nf, ], y[nf], cmp, "c_no_flagged"),
  run_cv(XL, y, cmp, "d_class_weights", weighted = TRUE)
)
rob_summ <- do.call(rbind, c(list(main$summ[main$summ$model %in% cmp, ]),
                             lapply(rob, `[[`, "summ")))
write.csv(rob_summ, file.path(OUT, "robustness_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(rob, `[[`, "res")), file.path(OUT, "robustness_folds.csv"),
          row.names = FALSE)

# 12. Permutation importance (best model and logistic, repeat-1 outer folds) --
# Drop in test-fold PR-AUC when one raw variable is shuffled (its missing flag
# moves with it). 5 shuffles per variable per fold.
perm_imp <- function(m, nperm = 5) {
  set.seed(SEED)
  f <- main$folds[[1]]
  do.call(rbind, lapply(1:K_OUT, function(k) {
    te <- which(f == k); Xt <- XL[te, ]; base <- ap(y[te], main$fits[[m]][[k]]$predict(Xt))
    do.call(rbind, lapply(names(XL), function(v) {
      d <- replicate(nperm, { Xp <- Xt; Xp[[v]] <- sample(Xp[[v]])
                              base - ap(y[te], main$fits[[m]][[k]]$predict(Xp)) })
      data.frame(model = m, fold = k, variable = v, drop = mean(d))
    }))
  }))
}
imp_raw <- do.call(rbind, lapply(cmp, perm_imp))
imp <- aggregate(drop ~ model + variable, imp_raw, mean)
imp$sd <- aggregate(drop ~ model + variable, imp_raw, sd)$drop
imp <- imp[order(imp$model, -imp$drop), ]
write.csv(imp, file.path(OUT, "importance.csv"), row.names = FALSE)
ib <- imp[imp$model == best, ]
save_fig("fig9_importance.png", ggplot(ib, aes(drop, reorder(variable, drop))) +
           geom_col(fill = COLS[["pulsar"]]) +
           geom_errorbarh(aes(xmin = drop - sd, xmax = drop + sd), height = .3) +
           labs(x = "Drop in PR-AUC when shuffled", y = NULL) + th, 6.5, 4.5)

# 13. Follow-up cut-off and capacity -----------------------------------------
# Lowest out-of-fold score where precision is still >= PREC_GOAL (largest recall).
pr_b <- pr_points(y, pb)
ok <- which(pr_b$precision >= PREC_GOAL)
cut <- if (length(ok)) pr_b$threshold[max(ok)] else .5
cut_row <- pr_b[max(ok), ]
cap <- do.call(rbind, lapply(CAPACITY, function(N) {
  top <- order(pb, decreasing = TRUE)[1:N]
  data.frame(N = N, pulsars_found = sum(y[top]), precision = mean(y[top]),
             recall = sum(y[top]) / sum(y), score_at_N = pb[top[N]])
}))
write.csv(cap, file.path(OUT, "capacity_topN.csv"), row.names = FALSE)
save_fig("fig10_capacity.png", ggplot(
  rbind(data.frame(n = pr_b$n_selected, value = pr_b$precision, what = "Precision"),
        data.frame(n = pr_b$n_selected, value = pr_b$recall, what = "Recall")),
  aes(n, value, linetype = what)) + geom_line(colour = COLS[["pulsar"]]) +
    geom_vline(xintercept = cut_row$n_selected, linetype = 3) +
    scale_x_continuous(limits = c(0, 600)) +
    labs(x = "Number of top-ranked sources followed up", y = NULL, linetype = NULL) + th)

# 14. Missed pulsars ----------------------------------------------------------
pul <- which(y == 1)
mp <- data.frame(infoL[pul, c("Source_Name", "CLASS1", "GLAT", "Flags")], score = pb[pul],
                 XL[pul, ])
mp$status <- ifelse(mp$score >= cut, "found_at_cutoff", "missed_at_cutoff")
mp$missed_at_0.5 <- mp$score < .5
write.csv(mp[order(mp$score), ], file.path(OUT, "pulsars_scored.csv"), row.names = FALSE)
cmpv <- c("LP_beta", "log_LP_SigCurv", "log_Signif", "log_VarIndex", "FracVar", "PL_Index")
mvf <- do.call(rbind, lapply(split(mp, mp$status), function(d) data.frame(
  status = d$status[1], n = nrow(d), pct_msp = 100 * mean(d$CLASS1 == "msp"),
  median_absGLAT = median(abs(d$GLAT)), pct_flagged = 100 * mean(d$Flags != 0),
  t(sapply(cmpv, function(v) median(d[[v]], na.rm = TRUE))))))
write.csv(mvf, file.path(OUT, "missed_vs_found.csv"), row.names = FALSE)
fb <- which(y == 0 & pb >= cut)
write.csv(data.frame(infoL[fb, c("Source_Name", "CLASS1", "GLAT")], score = pb[fb]),
          file.path(OUT, "blazars_above_cutoff.csv"), row.names = FALSE)

# 15. Final model, unassociated scores and OOD flag ---------------------------
set.seed(SEED)
final <- tune_fit(models[[best]], XL, y)
XU <- X[unas, ]
score <- final$predict(XU)
# Mahalanobis distance in the preprocessed space of the labelled sources
mu <- colMeans(pm); S <- cov(pm); Si <- solve(S + diag(1e-6, ncol(S)))
dl <- mahalanobis(pm, mu, Si, inverted = TRUE)
du <- mahalanobis(prep_apply(pp_all, XU), mu, Si, inverted = TRUE)
dcut <- quantile(dl, OOD_PCT)
cand <- data.frame(info[unas, c("Source_Name", "RA", "Dec", "GLON", "GLAT", "Flags")],
                   score = score, pass_cutoff = score >= cut,
                   mahal = du, ood_flag = du > dcut)
cand <- cand[order(-cand$score), ]
cand$rank <- seq_len(nrow(cand))
cand$rank_unflagged <- NA
cand$rank_unflagged[!cand$ood_flag] <- seq_len(sum(!cand$ood_flag))
write.csv(cand, file.path(OUT, "candidates.csv"), row.names = FALSE)
write.csv(head(cand[!cand$ood_flag, ], 10), file.path(OUT, "top10_unflagged.csv"), row.names = FALSE)
save_fig("fig11_unassoc_scores.png", ggplot(cand, aes(score, fill = ood_flag)) +
           geom_histogram(bins = 40, boundary = 0) + geom_vline(xintercept = cut, linetype = 2) +
           scale_fill_manual(values = c(`FALSE` = COLS[["unassociated"]], `TRUE` = "black"),
                             labels = c("In distribution", "OOD flag")) +
           labs(x = "Predicted pulsar probability", y = "Unassociated sources", fill = NULL) + th)

# 16. Log -----------------------------------------------------------------------
num_lines <- c(
  paste("Best model:", best),
  paste("Final model setting:", paste(names(final$par), unlist(final$par), sep = "=", collapse = ", ")),
  paste("Pulsars:", sum(y), " Blazars:", sum(1 - y), " Unassociated:", sum(unas)),
  paste("Baseline PR-AUC:", round(mean(y), 4), " Constant-prediction Brier:", round(brier_const, 4)),
  paste("Missing flags used (all labelled):", paste(pp_all$miss, collapse = ", ")),
  paste0("Cut-off (precision >= ", PREC_GOAL, "): ", round(cut, 4), "  recall ",
         round(cut_row$recall, 4), "  precision ", round(cut_row$precision, 4),
         "  labelled selected ", cut_row$n_selected),
  paste("Pulsars missed at cut-off:", sum(mp$status == "missed_at_cutoff"),
        " at 0.5:", sum(mp$missed_at_0.5)),
  paste("Blazars above cut-off:", length(fb)),
  paste0("OOD cut (", 100 * OOD_PCT, "th pct labelled Mahalanobis): ", round(dcut, 2)),
  paste("Unassociated passing cut-off:", sum(cand$pass_cutoff),
        " of these OOD-flagged:", sum(cand$pass_cutoff & cand$ood_flag),
        " total OOD-flagged:", sum(cand$ood_flag)),
  paste("Run time (min):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)))
writeLines(c(num_lines, "", "Main CV summary:", capture.output(print(main$summ, row.names = FALSE)),
             "", "Robustness:", capture.output(print(rob_summ[, c("check", "model", "n_pulsar",
               "n_blazar", "baseline_PR_AUC", "PR_AUC", "PR_AUC_sd")], row.names = FALSE)),
             "", "Capacity:", capture.output(print(cap, row.names = FALSE)),
             "", capture.output(sessionInfo())), file.path(OUT, "run_log.txt"))
message(paste(num_lines, collapse = "\n"))
message("Done. Zip the '", OUT, "' folder and upload it.")
