###############################################################################
# gi_rop_v1_1.R  Supplementary illustration: cross-validated generalized
# leverage (G_i) in the ROP cohort, with estimated probabilities.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose
#   Computes G_i for every subject under naive 10-fold CV in the ROP cohort and
#   the covariance penalty C = (2/n) sum p_i(1-p_i) G_i with p_i replaced by an
#   estimate (illustration only; the identity E[O_same] = E[C] requires true p).
#   Compares C with the observed Brier partitioning gap
#   Delta = Brier(subject-level CV) - Brier(naive CV).
#   p_i estimates: primary = subject-level 10-fold CV predictions averaged over
#   repeats (free of leakage); sensitivity = LOCO predictions.
#   Zero control: G_i under subject-level CV (N_CTRL subjects per repeat).
#
# Changes from v1 (2026-12-08): learners now come from rop_common_v1.R, so
#   XGBoost uses subsample 0.8 and colsample_bytree 0.8 and min_child_weight
#   from the full subject count, matching the simulation and Section 2.3.
#   Because subsampling draws from R's RNG, every CV run (base and each flip)
#   starts from set.seed(CV_SEED_BASE + r), so folds, seeds and other subjects'
#   outcomes are all held fixed when subject i is flipped; a refit check
#   (det_diff) is stored for every repeat. The plug-in variants of
#   gi_rop_summary_v1.R (own, common, loco) are now computed here, with the
#   common plug-in (penalized LR, mixed V1, subject-level CV) as primary.
#
# Data and CV match rop_tier2_sensitivity_v2.R: complete cases on BWGT, GA,
#   Avg_FiO2, Avg_SpO2, Severe_Hypoxemia__; outcome any ROP.
#   Predictor sets: fixed (BWGT, GA);
#   longitudinal V1 (Avg_FiO2, Severe_Hypoxemia__) and V2 (Avg_FiO2, Avg_SpO2);
#   mixed V1 and V2. Subject-level prediction = mean of row predictions.
#   Fold assignment for repeat r uses set.seed(r), as in Tier 2.
#   AUROC by the Mann-Whitney formula (no pROC).
#
# Inputs : config_local.R (ROP_DATA_FILE), scripts/rop_common_v1.R
# Run    : source("scripts/gi_rop_v1_1.R") from the ALL FILES project.
#          Resumes from checkpoints if interrupted.
# Outputs: <RESULTS_ROOT>/gi_rop_v1_1/
#   gi_rop_summary.csv, gi_rop_plugin_table.csv, gi_rop_subject_G.csv,
#   gi_rop_reps.csv, figure_gi_rop.tiff/.pdf, sessionInfo.txt, run_info.txt,
#   iters/
# Runtime: about 10 to 20 minutes on 10 workers (v1 took 11 minutes).
#
# Author: Joseph L. Hagan, ScD, MSPH
# Version: 1.1 (2026-12-09)
###############################################################################

# =============================================================================
# PATHS, LEARNERS, AUROC (shared with Tier 1 and Tier 2)
# =============================================================================
common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])
SCRIPT_NAME <- "gi_rop_v1_1"
OUT_DIR  <- file.path(RESULTS_ROOT, SCRIPT_NAME)
ckpt_dir <- file.path(OUT_DIR, "iters")
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# SETTINGS
# =============================================================================
N_REPS    <- 10L        # naive and subject-level fold-assignment repeats
K_FOLDS   <- 10L
N_CTRL    <- 3L
N_WORKERS <- max(1L, parallel::detectCores() - 2L)
OUTCOME   <- "any_rop"
SETS <- list(
  fixed        = c("BWGT", "GA"),
  long_V1      = c("Avg_FiO2", "Severe_Hypoxemia__"),
  long_V2      = c("Avg_FiO2", "Avg_SpO2"),
  mixed_V1     = c("BWGT", "GA", "Avg_FiO2", "Severe_Hypoxemia__"),
  mixed_V2     = c("BWGT", "GA", "Avg_FiO2", "Avg_SpO2"))
LEARNERS <- c("ridge", "xgboost")
CV_SEED_BASE <- 5000L   # CV run in repeat r starts from set.seed(CV_SEED_BASE + r)
LOCO_SEED    <- 20261209L

# =============================================================================
# DATA (as in Tier 2 v2)
# =============================================================================
dat  <- load_rop(unique(unlist(SETS)))
subj <- sort(unique(dat$Case_ID))
y_subj <- tapply(dat[[OUTCOME]], dat$Case_ID, max)[as.character(subj)]
HP <- compute_hp(length(subj))                      # fixed for every fit
cat(sprintf("ROP G_i illustration: %d rows, %d subjects, %d events (%.1f%%)\n",
            nrow(dat), length(subj), sum(y_subj), 100 * mean(y_subj)))
det <- check_xgb_determinism(as.matrix(dat[, SETS$mixed_V2]), dat[[OUTCOME]], HP)
cat(sprintf("XGBoost determinism: same seed max diff = %g (must be 0)\n", det[1]))
stopifnot(det[1] == 0)

# =============================================================================
# CV (fits from rop_common_v1.R; hyperparameters HP fixed from the full n)
# =============================================================================
naive_folds <- function(n_rows, r) { set.seed(r); sample(rep(seq_len(K_FOLDS), length.out = n_rows)) }
subject_folds <- function(case_ids, r) {           # returns row-level fold ids
  set.seed(r); ids <- unique(case_ids); n_s <- length(ids)
  fm <- setNames(rep(seq_len(min(K_FOLDS, n_s)), length.out = n_s), ids[sample(n_s)])
  as.integer(fm[as.character(case_ids)])
}
# Subject-level CV predictions for a given row-level fold vector
# seed: RNG reset before the run, so a flipped refit reuses the same draws
cv_subject_pred <- function(X, y, case_ids, fold, fit_fn, seed) {
  set.seed(seed)
  pr <- rep(NA_real_, nrow(X))
  for (f in sort(unique(fold))) {
    tr <- fold != f; te <- fold == f
    if (length(unique(y[tr])) < 2L) next
    pr[te] <- fit_fn(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], HP)
  }
  tapply(pr, case_ids, mean, na.rm = TRUE)[as.character(subj)]
}
auroc <- auroc_mw

# =============================================================================
# TASKS: (set x learner x repeat) for G_i; (set x learner) for LOCO
# =============================================================================
run_rep <- function(set_name, lrn, r) {
  cols <- SETS[[set_name]]; X <- as.matrix(dat[, cols, drop = FALSE])
  y <- dat[[OUTCOME]]; cid <- dat$Case_ID; fit_fn <- FITS[[lrn]]
  fN <- naive_folds(nrow(X), r); fS <- subject_folds(cid, r)
  sd_r <- CV_SEED_BASE + r
  yN <- cv_subject_pred(X, y, cid, fN, fit_fn, sd_r)
  det_diff <- max(abs(cv_subject_pred(X, y, cid, fN, fit_fn, sd_r) - yN))
  yS <- cv_subject_pred(X, y, cid, fS, fit_fn, sd_r)
  flipG <- function(s, fold, base) {
    yy <- y; rows <- cid == s; yy[rows] <- 1 - yy[rows]
    yf <- cv_subject_pred(X, yy, cid, fold, fit_fn, sd_r)
    k <- match(s, subj)
    if (y_subj[k] == 1) base[k] - yf[k] else yf[k] - base[k]
  }
  G  <- vapply(subj, flipG, numeric(1), fold = fN, base = yN)
  Gc <- vapply(subj[seq_len(N_CTRL)], flipG, numeric(1), fold = fS, base = yS)
  list(set = set_name, learner = lrn, rep = r,
       subj = data.frame(set = set_name, learner = lrn, rep = r, Case_ID = subj,
                         y = as.integer(y_subj), yhat_naive = as.numeric(yN),
                         yhat_subj = as.numeric(yS), G = as.numeric(G)),
       G_ctrl_maxabs = max(abs(Gc)), det_diff = det_diff)
}
run_loco <- function(set_name, lrn) {
  cols <- SETS[[set_name]]; X <- as.matrix(dat[, cols, drop = FALSE])
  y <- dat[[OUTCOME]]; cid <- dat$Case_ID
  fold <- match(cid, subj)                          # one subject per fold
  data.frame(set = set_name, learner = lrn, Case_ID = subj,
             p_loco = as.numeric(cv_subject_pred(X, y, cid, fold, FITS[[lrn]], LOCO_SEED)))
}

tasks <- rbind(
  expand.grid(set = names(SETS), learner = LEARNERS, rep = seq_len(N_REPS), stringsAsFactors = FALSE),
  expand.grid(set = names(SETS), learner = LEARNERS, rep = 0L, stringsAsFactors = FALSE))
tasks$file <- file.path(ckpt_dir, sprintf("%s_%s_r%02d.rds", tasks$set, tasks$learner, tasks$rep))
tasks <- tasks[order(tasks$learner != "xgboost", tasks$rep), ]   # slow tasks first
todo <- tasks[!file.exists(tasks$file), ]
cat(sprintf("%d of %d tasks to run on %d workers\n", nrow(todo), nrow(tasks), N_WORKERS))

run_task <- function(k) {
  tk <- todo[k, ]
  res <- tryCatch(if (tk$rep == 0L) run_loco(tk$set, tk$learner) else run_rep(tk$set, tk$learner, tk$rep),
                  error = function(e) list(error = conditionMessage(e)))
  saveRDS(res, tk$file); invisible(NULL)
}
t0 <- Sys.time()
if (nrow(todo) > 0) {
  cl <- parallel::makeCluster(N_WORKERS)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("dat", "subj", "y_subj", "SETS", "FITS", "OUTCOME", "K_FOLDS",
    "N_CTRL", "HP", "XGB_PARAMS", "XGB_NROUNDS", "CV_SEED_BASE", "LOCO_SEED",
    "fit_ridge", "fit_xgb", "naive_folds", "subject_folds",
    "cv_subject_pred", "run_rep", "run_loco", "todo"), envir = environment())
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / N_WORKERS))
  done <- 0L
  for (ch in chunks) {
    invisible(parallel::parLapplyLB(cl, ch, run_task)); done <- done + length(ch)
    cat(sprintf("[%s] %d / %d tasks done, %.1f min elapsed\n", format(Sys.time(), "%H:%M"),
                done, nrow(todo), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    flush.console()
  }
  parallel::stopCluster(cl); on.exit()
}

# =============================================================================
# SUMMARIZE
# =============================================================================
res <- lapply(tasks$file[file.exists(tasks$file)], readRDS)
err <- vapply(res, function(x) is.list(x) && !is.data.frame(x) && !is.null(x$error), logical(1))
if (any(err)) { cat(sum(err), "task(s) failed:\n"); print(unique(sapply(res[err], `[[`, "error"))) }
res  <- res[!err]
isL  <- vapply(res, is.data.frame, logical(1))
loco <- do.call(rbind, res[isL])
reps <- res[!isL]
sg   <- do.call(rbind, lapply(reps, `[[`, "subj"))
ctrl <- max(vapply(reps, `[[`, numeric(1), "G_ctrl_maxabs"))
detd <- max(vapply(reps, `[[`, numeric(1), "det_diff"))

# p-hat: subject-level CV prediction averaged over repeats (primary); LOCO (sensitivity)
ph <- aggregate(yhat_subj ~ set + learner + Case_ID, data = sg, FUN = mean)
names(ph)[4] <- "p_subjcv"
sg <- merge(sg, ph, by = c("set", "learner", "Case_ID"))
sg <- merge(sg, loco, by = c("set", "learner", "Case_ID"))
write.csv(sg, file.path(OUT_DIR, "gi_rop_subject_G.csv"), row.names = FALSE)

per_rep <- do.call(rbind, lapply(split(sg, list(sg$set, sg$learner, sg$rep), drop = TRUE), function(x)
  data.frame(set = x$set[1], learner = x$learner[1], rep = x$rep[1],
    C_subjcv = 2 * mean(x$p_subjcv * (1 - x$p_subjcv) * x$G),
    C_loco   = 2 * mean(x$p_loco * (1 - x$p_loco) * x$G),
    brier_naive = mean((x$yhat_naive - x$y)^2), brier_subj = mean((x$yhat_subj - x$y)^2),
    auc_naive = auroc(x$yhat_naive, x$y), auc_subj = auroc(x$yhat_subj, x$y),
    mean_G = mean(x$G), median_G = median(x$G), frac_G_neg = mean(x$G < -1e-10))))
per_rep$Delta <- per_rep$brier_subj - per_rep$brier_naive
write.csv(per_rep, file.path(OUT_DIR, "gi_rop_reps.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(split(per_rep, list(per_rep$set, per_rep$learner), drop = TRUE), function(x)
  data.frame(set = x$set[1], learner = x$learner[1], reps = nrow(x),
    C_subjcv = mean(x$C_subjcv), C_loco = mean(x$C_loco),
    Delta = mean(x$Delta), Delta_sd = sd(x$Delta),
    ratio_subjcv = mean(x$C_subjcv) / mean(x$Delta), ratio_loco = mean(x$C_loco) / mean(x$Delta),
    brier_naive = mean(x$brier_naive), brier_subj = mean(x$brier_subj),
    auc_naive = mean(x$auc_naive), auc_subj = mean(x$auc_subj),
    mean_G = mean(x$mean_G), median_G = mean(x$median_G), frac_G_neg = mean(x$frac_G_neg))))
summ <- summ[order(summ$learner, match(summ$set, names(SETS))), ]; rownames(summ) <- NULL
write.csv(summ, file.path(OUT_DIR, "gi_rop_summary.csv"), row.names = FALSE)

# Plug-in variants (formerly gi_rop_summary_v1.R): own = learner's subject-CV
# p-hat; common = penalized LR mixed V1 subject-CV p-hat for both learners
# (primary; Efron 2004, Remark A); loco = learner's LOCO p-hat.
ref <- unique(sg[sg$learner == "ridge" & sg$set == "mixed_V1", c("Case_ID", "p_subjcv")])
sg$p_common <- ref$p_subjcv[match(sg$Case_ID, ref$Case_ID)]
pen <- function(p, G) 2 * mean(p * (1 - p) * G)
per <- do.call(rbind, lapply(split(sg, list(sg$set, sg$learner, sg$rep), drop = TRUE), function(x)
  data.frame(set = x$set[1], learner = x$learner[1], rep = x$rep[1],
             C_own = pen(x$p_subjcv, x$G), C_common = pen(x$p_common, x$G),
             C_loco = pen(x$p_loco, x$G),
             Delta = mean((x$yhat_subj - x$y)^2) - mean((x$yhat_naive - x$y)^2),
             mean_G = mean(x$G))))
plug <- do.call(rbind, lapply(split(per, list(per$set, per$learner), drop = TRUE), function(x) {
  m <- colMeans(x[, c("C_own", "C_common", "C_loco", "Delta", "mean_G")])
  data.frame(set = x$set[1], learner = x$learner[1], reps = nrow(x), t(m),
             ratio_own = m[["C_own"]] / m[["Delta"]], ratio_common = m[["C_common"]] / m[["Delta"]],
             ratio_loco = m[["C_loco"]] / m[["Delta"]], row.names = NULL)
}))
plug <- plug[order(plug$learner, match(plug$set, names(SETS))), ]
write.csv(plug, file.path(OUT_DIR, "gi_rop_plugin_table.csv"), row.names = FALSE)

# Figure: distribution of G_i (subject means over repeats) by set and learner
gm <- aggregate(G ~ set + learner + Case_ID, data = sg, FUN = mean)
gm$grp <- factor(paste(gm$learner, gm$set),
                 levels = as.vector(t(outer(LEARNERS, names(SETS), paste))))
draw <- function() {
  op <- par(mar = c(7.5, 4.8, 1, 1), las = 2, mgp = c(3.4, 0.7, 0))
  boxplot(G ~ grp, data = gm, xlab = "", ylab = expression(paste("Subject ", G[i], " (mean over repeats)")),
          col = rep(c("grey85", "grey55"), each = length(SETS)), outline = TRUE, cex = 0.5)
  abline(h = 0, lty = 2, col = "grey40"); par(op)
}
tiff(file.path(OUT_DIR, "figure_gi_rop.tiff"), width = 7, height = 4.5, units = "in", res = 600,
     compression = "lzw"); draw(); dev.off()
pdf(file.path(OUT_DIR, "figure_gi_rop.pdf"), width = 7, height = 4.5); draw(); dev.off()

write_run_files(OUT_DIR, SCRIPT_NAME,
                c(paste("subjects:", length(subj), " events:", sum(y_subj)),
                  paste("zero control max |G|:", ctrl), paste("refit max diff:", detd)))

op <- options(width = 200)
cat(sprintf("\nZero control: max |G_i| under subject-level CV = %g\n", ctrl))
cat(sprintf("Refit check: max |difference| between identical CV runs = %g (must be 0)\n", detd))
cat("\n=== ROP G_i illustration (any ROP; p estimated) ===\n")
print(format(summ, digits = 3), row.names = FALSE)
cat("\n=== Plug-in variants: ratio C / Delta (common = primary) ===\n")
print(format(plug[, c("learner", "set", "Delta", "C_common", "ratio_common", "ratio_own",
                      "ratio_loco", "mean_G")], digits = 3), row.names = FALSE)
cat("\nC is an approximation here: the identity with same-predictor optimism needs the true p.\n")
options(op)
