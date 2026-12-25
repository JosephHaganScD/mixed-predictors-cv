###############################################################################
# diag_05b_pooled_auroc_rop_v1.R  Pooled AUROC pessimism in the ROP empirical
# illustration: leave-one-cluster-out (LOCO) versus leave-pair-out (LPO).
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose
#   LOCO, the reference estimator in Section 2.8, pools held-out predictions
#   from n different models, which biases the pooled AUROC downward (an
#   intercept-only model has LOCO AUROC 0). LPO holds out one event and one
#   nonevent together and compares their predictions from the same model, so
#   it has no pooling bias. This script compares, for the primary outcome:
#     LOCO AUROC (as reported), LPO AUROC (all event-nonevent pairs),
#     pooled subject-level 10-fold AUROC and mean within-fold AUROC (50 repeats),
#     naive 10-fold AUROC (50 repeats),
#   for the fixed-only configuration (8 predictors, Tier 1 data, 100 subjects)
#   and the reduced fixed configuration (BWGT + GA, Tier 2 data, 101 subjects),
#   under penalized LR and XGBoost, plus the intercept-only LOCO check on the
#   actual outcome vector.
#
# Inputs : rop_common_v1.R (learners, hyperparameters, CV functions, data);
#          config_local.R (ROP_DATA_FILE)
# Outputs (RESULTS_ROOT/diag_05b_pooled_auroc_rop_v1/):
#   diag05b_results.csv, diag05b_log.txt, run_info.txt, sessionInfo.txt
# Run: source("scripts/diag_05b_pooled_auroc_rop_v1.R") with the repo open as
#   an RStudio project. About 15 to 30 minutes (XGBoost LPO: ~2,500 fits per
#   configuration).
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-24)
###############################################################################

common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])
SCRIPT_NAME <- "diag_05b_pooled_auroc_rop_v1"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
N_REPS <- 50L; K_FOLDS <- 10L; LPO_SEED <- 20261224L
LRNS <- if (exists("DIAG05_LEARNERS")) DIAG05_LEARNERS else names(FITS)

long_vars  <- c("Avg_FiO2", "Avg_SpO2", "Severe_Hypoxemia__",
                "Amb_Hyperox_", "Iatr_HyperOx_", "Swings", "Tit_Index")
fixed_vars <- c("BWGT", "GA", "AP5", "HISP", "black", "white", "asian", "other")
long_v     <- c("Avg_FiO2", "Avg_SpO2", "Severe_Hypoxemia__")  # Tier 2 variable union
CONFIGS <- list(
  fixed8 = list(data_vars = c(fixed_vars, long_vars), cols = fixed_vars,
                label = "Fixed-only (8), Tier 1 data"),
  bwgt_ga = list(data_vars = c("BWGT", "GA", long_v), cols = c("BWGT", "GA"),
                 label = "Fixed BWGT+GA, Tier 2 data"))

# Mean within-fold AUROC for one subject-level fold assignment
within_fold_auc <- function(X, y, cid, fit_fn, hp, k, seed) {
  set.seed(seed)
  ids <- unique(cid); n_s <- length(ids)
  fm  <- setNames(rep(seq_len(min(k, n_s)), length.out = n_s), ids[sample(n_s)])
  fold <- as.integer(fm[as.character(cid)])
  a <- vapply(sort(unique(fold)), function(f) {
    tr <- fold != f; te <- fold == f
    p <- fit_fn(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], hp)
    s <- row_to_subject(cid[te], p, y[te]); auroc_mw(s$p, s$y)
  }, 0)
  mean(a, na.rm = TRUE)
}
# Leave-pair-out AUROC over all event-nonevent pairs
lpo_auc <- function(X, y, cid, fit_fn, hp) {
  sy  <- tapply(y, cid, function(v) v[1L]); ids <- names(sy)
  pr  <- expand.grid(e = ids[sy == 1], c = ids[sy == 0], stringsAsFactors = FALSE)
  win <- vapply(seq_len(nrow(pr)), function(j) {
    hold <- cid %in% c(pr$e[j], pr$c[j])
    set.seed(LPO_SEED + j)
    p <- fit_fn(X[!hold, , drop = FALSE], y[!hold], X[hold, , drop = FALSE], hp)
    s <- tapply(p, cid[hold], mean)
    (s[pr$e[j]] > s[pr$c[j]]) + 0.5 * (s[pr$e[j]] == s[pr$c[j]])
  }, 0)
  c(auc = mean(win), pairs = length(win))
}

log_file <- file.path(OUT_DIR, "diag05b_log.txt")
sink(log_file, split = TRUE)
tryCatch({
  cat(sprintf("diag_05b pooled AUROC pessimism, ROP primary outcome\n%s\n\n", Sys.time()))
  rows <- list()
  for (cf in names(CONFIGS)) {
    C <- CONFIGS[[cf]]
    dat <- load_rop(C$data_vars)
    X <- as.matrix(dat[, C$cols, drop = FALSE]); y <- dat$any_rop; cid <- dat$Case_ID
    n_s <- length(unique(cid)); hp <- compute_hp(n_s)
    sy <- tapply(y, cid, function(v) v[1L])
    loco0 <- vapply(names(sy), function(i) mean(sy[names(sy) != i]), 0)
    cat(sprintf("%s: %d subjects, %d events; intercept-only LOCO AUROC = %.3f (expect 0)\n",
                C$label, n_s, sum(sy), auroc_mw(loco0, as.numeric(sy))))
    for (lrn in LRNS) {
      fit_fn <- FITS[[lrn]]; t0 <- Sys.time()
      loco  <- cv_loco(X, y, cid, fit_fn, hp, 20261209L)$auc
      lpo   <- lpo_auc(X, y, cid, fit_fn, hp)
      subj  <- vapply(seq_len(N_REPS), function(r) cv_subject(X, y, cid, fit_fn, hp, K_FOLDS, r), 0)
      wfold <- vapply(seq_len(N_REPS), function(r) within_fold_auc(X, y, cid, fit_fn, hp, K_FOLDS, r), 0)
      naive <- vapply(seq_len(N_REPS), function(r) cv_naive(X, y, cid, fit_fn, hp, K_FOLDS, r), 0)
      rows[[length(rows) + 1]] <- data.frame(config = cf, label = C$label, learner = lrn,
        n_subj = n_s, events = sum(sy), auc_naive = mean(naive), auc_subj_pooled = mean(subj),
        auc_subj_within = mean(wfold), auc_loco = loco, auc_lpo = lpo[["auc"]],
        lpo_pairs = lpo[["pairs"]], opt_naive_vs_loco = mean(naive) - loco,
        opt_naive_vs_lpo = mean(naive) - lpo[["auc"]], stringsAsFactors = FALSE)
      cat(sprintf("  %-8s naive %.3f | subj pooled %.3f, within %.3f | LOCO %.3f | LPO %.3f (%d pairs) [%.1f min]\n",
                  lrn, mean(naive), mean(subj), mean(wfold), loco, lpo[["auc"]], lpo[["pairs"]],
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      flush.console()
    }
  }
  res <- do.call(rbind, rows)
  write.csv(res, file.path(OUT_DIR, "diag05b_results.csv"), row.names = FALSE)
  cat("\n"); print(format(res[, -2], digits = 3), row.names = FALSE)
  write_run_files(OUT_DIR, SCRIPT_NAME, c(paste("N_REPS:", N_REPS), paste("learners:", paste(LRNS, collapse = ", "))))
  cat("\nDone. Send diag05b_log.txt.\n")
}, finally = sink())
