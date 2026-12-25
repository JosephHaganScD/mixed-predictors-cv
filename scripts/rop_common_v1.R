###############################################################################
# rop_common_v1.R  Shared settings and functions for the ROP empirical
# illustration. Sourced by rop_tier1_analysis_v2.R, rop_tier2_sensitivity_v2.R
# and gi_rop_v1_1.R; not run on its own.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: one definition of the learners, hyperparameters and AUROC used in
#   every ROP script, matching manuscript Section 2.3 and the simulation code
#   (learners.R):
#   Penalized LR: glmnet ridge, lambda = log(1 + 1/n)/n.
#   XGBoost: max_depth 4, eta 0.1, nrounds 50, subsample 0.8,
#     colsample_bytree 0.8, min_child_weight = max(1, floor(n/20)), nthread 1.
#   n = subject count of the full analysis dataset, computed once and held
#   fixed across every fold and strategy (Section 2.3). The 2026-07-02 ROP runs
#   used no subsampling and a fold-specific min_child_weight; both now match.
#   AUROC orientation fixed: pROC::roc(levels = c(0, 1), direction = "<"),
#   cross-checked against the Mann-Whitney formula. The 2026-07-02 runs used
#   pROC's default direction ("auto"), which flips curves below 0.5.
#   XGBoost subsampling draws from R's RNG, so each CV run calls set.seed()
#   first; check_xgb_determinism() confirms identical refits.
#
# Inputs : config_local.R (REPO_DIR, RESULTS_ROOT, ROP_DATA_FILE)
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-09)
###############################################################################

find_config <- function() {
  starts <- unique(c(getwd(),
    tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL),
    tryCatch(dirname(rstudioapi::getSourceEditorContext()$path), error = function(e) NULL)))
  for (d in starts) {
    d <- normalizePath(d, winslash = "/", mustWork = FALSE)
    for (k in 1:4) {                      # walk up at most 4 levels
      f <- file.path(d, "config_local.R")
      if (file.exists(f)) return(f)
      d <- dirname(d)
    }
  }
  stop("config_local.R not found. Open the repo as an RStudio project ",
       "(or setwd() to the repo root).")
}
source(find_config())
stopifnot(exists("REPO_DIR"))
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
if (!exists("ROP_DATA_FILE")) stop("Add ROP_DATA_FILE <- \"...\" to config_local.R")
stopifnot(file.exists(ROP_DATA_FILE))
suppressPackageStartupMessages({ library(glmnet); library(xgboost); library(pROC) })

# -----------------------------------------------------------------------------
# Data: complete cases on the variables needed, binary outcomes added
# -----------------------------------------------------------------------------
load_rop <- function(vars) {
  raw <- read.csv(ROP_DATA_FILE, stringsAsFactors = FALSE)
  cc  <- complete.cases(raw[, vars])
  dat <- raw[cc, ]
  dat$any_rop    <- as.integer(dat$ROP >= 1)
  dat$severe_rop <- as.integer(dat$ROP == 2)
  dat <- dat[order(dat$Case_ID), ]
  attr(dat, "n_excluded_rows") <- sum(!cc)
  dat
}

# -----------------------------------------------------------------------------
# Hyperparameters: computed once from the full subject count
# -----------------------------------------------------------------------------
compute_hp <- function(n_subj_full)
  list(lambda = log(1 + 1 / n_subj_full) / n_subj_full,
       mcw    = max(1L, floor(n_subj_full / 20L)))

XGB_PARAMS <- list(objective = "binary:logistic", max_depth = 4, eta = 0.1,
                   subsample = 0.8, colsample_bytree = 0.8, nthread = 1)
XGB_NROUNDS <- 50L

fit_ridge <- function(X_train, y_train, X_test, hp) {
  fit <- tryCatch(
    glmnet::glmnet(X_train, y_train, family = "binomial", alpha = 0,
                   lambda = hp$lambda, standardize = TRUE),
    error = function(e) glmnet::glmnet(X_train, y_train, family = "binomial",
                                       alpha = 0, lambda = max(hp$lambda, 0.01),
                                       standardize = TRUE))
  as.numeric(predict(fit, newx = X_test, s = fit$lambda[1L], type = "response"))
}
fit_xgb <- function(X_train, y_train, X_test, hp) {
  dtr <- xgboost::xgb.DMatrix(data = X_train, label = y_train)
  fit <- xgboost::xgb.train(params = c(XGB_PARAMS, list(min_child_weight = hp$mcw)),
                            data = dtr, nrounds = XGB_NROUNDS, verbose = 0)
  as.numeric(predict(fit, xgboost::xgb.DMatrix(data = X_test)))
}
FITS <- list(ridge = fit_ridge, xgboost = fit_xgb)

# -----------------------------------------------------------------------------
# AUROC: Mann-Whitney (fast) and oriented pROC object (for DeLong CIs)
# -----------------------------------------------------------------------------
auroc_mw <- function(p, y) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
roc_oriented <- function(y, p)
  pROC::roc(response = as.numeric(y), predictor = as.numeric(p),
            levels = c(0, 1), direction = "<", quiet = TRUE)

# Subject-level probability = mean of row predictions; y = subject outcome
row_to_subject <- function(case_ids, row_preds, row_y) {
  sp <- tapply(row_preds, case_ids, mean, na.rm = TRUE)
  sy <- tapply(row_y, case_ids, function(x) x[1L])[names(sp)]
  list(p = as.numeric(sp), y = as.numeric(sy), id = names(sp))
}

# -----------------------------------------------------------------------------
# XGBoost determinism check: same seed, same data, identical predictions
# -----------------------------------------------------------------------------
check_xgb_determinism <- function(X, y, hp) {
  set.seed(1L); a <- fit_xgb(X, y, X, hp)
  set.seed(1L); b <- fit_xgb(X, y, X, hp)
  set.seed(2L); c2 <- fit_xgb(X, y, X, hp)
  c(same_seed_maxdiff = max(abs(a - b)), diff_seed_maxdiff = max(abs(a - c2)))
}

# -----------------------------------------------------------------------------
# Tier 1 and Tier 2 CV functions (AUROC per strategy). hp from the full data.
# Repeat r: set.seed(r) draws the folds, and the RNG stream then continues
# into the fits, so XGBoost subsampling is reproducible for each r.
# -----------------------------------------------------------------------------
cv_auc <- function(X, y, case_ids, fit_fn, hp, fold) {
  preds <- rep(NA_real_, nrow(X))
  for (f in sort(unique(fold))) {
    tr <- fold != f; te <- fold == f
    if (length(unique(y[tr])) < 2L) next
    preds[te] <- fit_fn(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], hp)
  }
  ok <- !is.na(preds)
  s <- row_to_subject(case_ids[ok], preds[ok], y[ok])
  auroc_mw(s$p, s$y)
}
cv_naive <- function(X, y, case_ids, fit_fn, hp, k, seed) {
  set.seed(seed)
  fold <- sample(rep(seq_len(k), length.out = nrow(X)))
  cv_auc(X, y, case_ids, fit_fn, hp, fold)
}
cv_subject <- function(X, y, case_ids, fit_fn, hp, k, seed) {
  set.seed(seed)
  ids <- unique(case_ids); n_s <- length(ids)
  fm  <- setNames(rep(seq_len(min(k, n_s)), length.out = n_s), ids[sample(n_s)])
  cv_auc(X, y, case_ids, fit_fn, hp, as.integer(fm[as.character(case_ids)]))
}
cv_loco <- function(X, y, case_ids, fit_fn, hp, seed) {
  set.seed(seed)
  ids <- unique(case_ids); sp <- setNames(numeric(length(ids)), ids)
  for (id in ids) {
    te <- case_ids == id; tr <- !te
    sp[as.character(id)] <- mean(fit_fn(X[tr, , drop = FALSE], y[tr],
                                        X[te, , drop = FALSE], hp))
  }
  sy <- tapply(y, case_ids, function(x) x[1L])[names(sp)]
  roc_obj <- roc_oriented(sy, sp)
  auc_mw  <- auroc_mw(as.numeric(sp), as.numeric(sy))
  stopifnot(abs(as.numeric(pROC::auc(roc_obj)) - auc_mw) < 1e-10)  # orientation check
  list(auc = auc_mw, ci = as.numeric(pROC::ci.auc(roc_obj, method = "delong")))
}

# One (predictor set x learner x outcome) configuration
run_config <- function(dat, outcome_var, pred_cols, label, lrn, n_reps, k,
                       loco_seed = 20261209L) {
  cat(sprintf("  %-55s", label)); flush.console()
  X <- as.matrix(dat[, pred_cols, drop = FALSE]); y <- dat[[outcome_var]]
  cid <- dat$Case_ID; fit_fn <- FITS[[lrn]]
  hp  <- compute_hp(length(unique(cid)))
  naive <- vapply(seq_len(n_reps), function(r) cv_naive(X, y, cid, fit_fn, hp, k, r), 0)
  subj  <- vapply(seq_len(n_reps), function(r) cv_subject(X, y, cid, fit_fn, hp, k, r), 0)
  loco  <- cv_loco(X, y, cid, fit_fn, hp, loco_seed)
  cat(" done\n")
  q <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  list(config = label, learner = lrn, outcome = outcome_var,
       predictors = paste(pred_cols, collapse = "+"),
       naive_aucs = naive, subj_aucs = subj, loco_auc = loco$auc, loco_ci = loco$ci,
       mean_naive = mean(naive), mean_subj = mean(subj),
       mean_naive_opt = mean(naive) - loco$auc, mean_subj_dev = mean(subj) - loco$auc,
       pi_naive = q(naive), pi_subj = q(subj),
       pi_naive_opt = q(naive - loco$auc), pi_subj_dev = q(subj - loco$auc))
}

print_config <- function(res) {
  cat(sprintf("%-12s  %-11s %7.3f  [%5.3f, %5.3f]  %+7.3f  [%+.3f, %+.3f]\n",
              substr(res$config, 1, 12), "Naive 10f", res$mean_naive,
              res$pi_naive[1], res$pi_naive[2], res$mean_naive_opt,
              res$pi_naive_opt[1], res$pi_naive_opt[2]))
  cat(sprintf("%-12s  %-11s %7.3f  [%5.3f, %5.3f]  %+7.3f  [%+.3f, %+.3f]\n",
              "", "Subject 10f", res$mean_subj, res$pi_subj[1], res$pi_subj[2],
              res$mean_subj_dev, res$pi_subj_dev[1], res$pi_subj_dev[2]))
  cat(sprintf("%-12s  %-11s %7.3f  [%5.3f, %5.3f]  (reference; DeLong CI)\n",
              "", "LOCO", res$loco_auc, res$loco_ci[1], res$loco_ci[3]))
}

# Tidy one-row-per-configuration summary for later table building
tidy_config <- function(res, extra = list())
  data.frame(extra, outcome = res$outcome, learner = res$learner, config = res$config,
             predictors = res$predictors,
             auc_naive = res$mean_naive, pi_naive_lo = res$pi_naive[1], pi_naive_hi = res$pi_naive[2],
             auc_subj = res$mean_subj, pi_subj_lo = res$pi_subj[1], pi_subj_hi = res$pi_subj[2],
             auc_loco = res$loco_auc, loco_ci_lo = res$loco_ci[1], loco_ci_hi = res$loco_ci[3],
             opt_naive = res$mean_naive_opt, opt_naive_lo = res$pi_naive_opt[1],
             opt_naive_hi = res$pi_naive_opt[2], dev_subj = res$mean_subj_dev,
             dev_subj_lo = res$pi_subj_dev[1], dev_subj_hi = res$pi_subj_dev[2],
             row.names = NULL)

write_run_files <- function(out_dir, script_name, extra = character()) {
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  writeLines(c(paste("script:", script_name), paste("run date:", Sys.time()),
               paste("R:", R.version.string),
               paste("xgboost:", as.character(packageVersion("xgboost"))),
               paste("glmnet:", as.character(packageVersion("glmnet"))),
               paste("pROC:", as.character(packageVersion("pROC"))),
               "manuscript: SiM (mixed predictors)", extra),
             file.path(out_dir, "run_info.txt"))
}
