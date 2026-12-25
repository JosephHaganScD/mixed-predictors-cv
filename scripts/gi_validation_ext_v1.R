###############################################################################
# gi_validation_ext_v1.R  Extension of the G_i validation simulation:
# rows per subject (T) sweep, null signal, and the exact intercept-only case.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose
#   gi_validation_v1.R validated the covariance-penalty identity and
#   Proposition 1 (Appendix A.7), E(G_i) ~ [(T - 1)/(nT - 1)](1 + sum_d rbar_d),
#   at T = 30 only. This extension tests the T dependence and the null case:
#     T sweep : T in {2, 5, 10}; fixed-only (p_F = 5) and longitudinal-only
#               (p_L = 5, ICC 0.7, rho 0.7); n = 50; R2_total = 0.15.
#               (T = 30 counterparts are conditions 1 and 3 of gi_validation_v1.)
#     Null    : R2_total = 0, T = 30, n = 50; fixed-only and longitudinal-only.
#   8 conditions x 100 iterations x 2 learners. Everything else (learners,
#   hyperparameters, folds, outcome flipping, identity and decomposition
#   quantities, external bridge, AUROC, row-level matching rate) is exactly as
#   in gi_validation_v1.R.
#   Added per iteration:
#     G_int  : exact G_i of the intercept-only rule (training-fold event
#              proportion) under the same naive folds, computed in closed form
#              (mean over the subject's held-out rows of m_if / N_f). Its
#              expectation is (T - 1)/(nT - 1) exactly (Appendix A.7).
#     E_G_pred: Proposition 1 prediction for the condition.
#
# Run modes (RUN_MODE in config_local.R; default "shakedown"):
#   "shakedown": 2 iterations per condition; projects the full run time.
#   "full": 100 iterations per condition. Both resume from checkpoints.
# Before running: nothing in this file is edited. With the repo open as an
#   RStudio project: source("scripts/gi_validation_ext_v1.R").
# Outputs (RESULTS_ROOT/gi_validation_ext_v1/<mode>/):
#   gi_ext_iterations.csv, gi_ext_condsummary.csv, gi_ext_subject_G.rds,
#   gi_ext_sessionInfo.txt, run_info.txt, iters/ (checkpoints).
#
# Author: Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-25)
###############################################################################

# =============================================================================
# PATHS AND RUN MODE (from config_local.R)
# =============================================================================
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
  stop("config_local.R not found. Copy config_local_TEMPLATE.R to ",
       "config_local.R in the repo root, set REPO_DIR, and open the repo ",
       "as an RStudio project (or setwd() to the repo root).")
}
source(find_config())
stopifnot(exists("REPO_DIR"), dir.exists(REPO_DIR))
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
if (!exists("RUN_MODE"))     RUN_MODE <- "shakedown"
stopifnot(RUN_MODE %in% c("shakedown", "full"))
SCRIPT_NAME <- "gi_validation_ext_v1"
OUT_DIR     <- file.path(RESULTS_ROOT, SCRIPT_NAME, RUN_MODE)

# =============================================================================
# SETTINGS
# =============================================================================
N_ITER      <- if (RUN_MODE == "full") 100L else 2L
N_ITER_FULL <- 100L          # used to project full-run time from the shakedown
MASTER_SEED <- 20261225L     # same seeds in both modes (shakedown = first 2 iterations)
N_WORKERS   <- max(1L, parallel::detectCores() - 2L)
K_FOLDS     <- 10L
N_TEST      <- 5000L         # external cohort, as in the manuscript (n_test = 5,000)
N_CTRL      <- 3L            # subject-level CV control flips per dataset
LEARNERS    <- c("ridge_linear", "xgboost")
RESUME      <- TRUE

# =============================================================================
# CONDITIONS
# =============================================================================
mk <- function(set, ICC, rho, n, R2, T, arm) {
  p_F <- if (set == "longitudinal_only") 0L else 5L
  p_L <- if (set == "fixed_only") 0L else 5L
  data.frame(predictor_set = set, p_F = p_F, p_L = p_L, ICC = ICC, rho = rho,
             n = as.integer(n), R2_total = R2, T = as.integer(T),
             allocation = "NA", arm = arm, stringsAsFactors = FALSE)
}
g <- list()
for (T in c(2L, 5L, 10L)) {
  g[[length(g) + 1]] <- mk("fixed_only", 0, 0, 50, 0.15, T, "T_sweep")
  g[[length(g) + 1]] <- mk("longitudinal_only", 0.7, 0.7, 50, 0.15, T, "T_sweep")
}
g[[length(g) + 1]] <- mk("fixed_only", 0, 0, 50, 0, 30L, "null")
g[[length(g) + 1]] <- mk("longitudinal_only", 0.7, 0.7, 50, 0, 30L, "null")
conditions <- do.call(rbind, g)
conditions$cond_id     <- seq_len(nrow(conditions))
conditions$target_prev <- 0.48
conditions$label <- with(conditions, sprintf("%s_ICC%.1f_n%d_R2%.2f_T%d",
  c(fixed_only = "fixed", longitudinal_only = "long")[predictor_set], ICC, n, R2_total, T))
# Proposition 1 prediction: [(T-1)/(nT-1)] (1 + sum_d rbar_d)
rho_bar <- function(rho, T) if (T < 2) 0 else 2 / (T * (T - 1)) * sum((T - seq_len(T - 1)) * rho^seq_len(T - 1))
conditions$E_G_pred <- with(conditions, mapply(function(pF, pL, icc, rho, n, T)
  (T - 1) / (n * T - 1) * (1 + pF * 1 + pL * (icc + (1 - icc) * rho_bar(rho, T))),
  p_F, p_L, ICC, rho, n, T))
conditions$E_G_int <- with(conditions, (T - 1) / (n * T - 1))
stopifnot(nrow(conditions) == 8L)

# =============================================================================
# HELPERS
# =============================================================================
auroc <- function(p, y) {                    # Mann-Whitney; P(p_case > p_control)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
nn_match_rate <- function(dl, K, seed) {     # row-level folds drawn here
  cols <- grep("^X_(F|L)_[0-9]+$", names(dl), value = TRUE)
  if (!length(cols)) return(NA_real_)
  X <- scale(as.matrix(dl[, cols, drop = FALSE]))
  X[is.na(X)] <- 0                            # constant columns
  set.seed(seed)
  f <- sample(rep_len(seq_len(K), nrow(X)))
  hit <- logical(nrow(X))
  for (k in seq_len(K)) {
    te <- which(f == k); tr <- which(f != k)
    A <- X[te, , drop = FALSE]; B <- X[tr, , drop = FALSE]
    d <- outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B)
    hit[te] <- dl$subject_id[tr][max.col(-d, ties.method = "first")] == dl$subject_id[te]
  }
  mean(hit)
}

# =============================================================================
# ONE ITERATION (all learners)
# =============================================================================
run_gi_iteration <- function(cond, iter_id) {

  iter_seed <- MASTER_SEED + cond$cond_id * 1000000L + iter_id * 100L
  n <- cond$n; p_F <- cond$p_F; p_L <- cond$p_L; T_CONST <- cond$T

  betas <- compute_signal_allocation(cond$R2_total, cond$allocation, p_F, p_L,
                                     ICC = cond$ICC, rho = cond$rho, T_const = T_CONST)
  alpha <- calibrate_intercept(betas$beta_F, betas$beta_L, p_F, p_L,
                               ICC = cond$ICC, rho = cond$rho, T_const = T_CONST,
                               target_prev = cond$target_prev, seed = iter_seed + 1L)
  coh <- generate_cohort(n, T_CONST, p_F, p_L, betas$beta_F, betas$beta_L,
                         ICC = cond$ICC, rho = cond$rho, alpha = alpha,
                         seed = iter_seed + 2L)
  data_long <- coh$data_long
  wide      <- coh$data_wide
  y         <- wide$Y
  if (sum(y) < 3L || sum(1 - y) < 3L) stop("Degenerate dataset: events = ", sum(y))

  eta <- rep(alpha, n)
  if (p_F > 0) eta <- eta + as.matrix(wide[, paste0("X_F_", seq_len(p_F))]) %*% betas$beta_F
  if (p_L > 0) eta <- eta + as.matrix(wide[, paste0("X_L_bar_", seq_len(p_L))]) %*% betas$beta_L
  p_true <- as.numeric(plogis(eta))
  pvar   <- p_true * (1 - p_true)

  test_long <- generate_test_cohort(N_TEST, T_CONST, p_F, p_L, betas$beta_F, betas$beta_L,
                                    ICC = cond$ICC, rho = cond$rho, alpha = alpha,
                                    seed = iter_seed + 3L)$data_long

  folds_naive   <- make_naive_folds(data_long,   K = K_FOLDS, seed = iter_seed + 4L)
  folds_subject <- make_subject_folds(data_long, K = K_FOLDS, seed = iter_seed + 4L)
  nn_rate <- tryCatch(nn_match_rate(data_long, K_FOLDS, iter_seed + 5L),
                      error = function(e) NA_real_)

  # exact G_i of the intercept-only rule under the same naive folds
  sid <- as.integer(data_long$subject_id)
  N_f <- tabulate(folds_naive, nbins = K_FOLDS)          # rows per fold (test)
  N_tr <- nrow(data_long) - N_f                          # training rows per fold
  G_int <- vapply(seq_len(n), function(s) {
    r <- which(sid == s); f <- folds_naive[r]
    m_tr <- vapply(f, function(ff) sum(sid == s & folds_naive != ff), numeric(1))
    mean(m_tr / N_tr[f])
  }, numeric(1))

  S      <- seq_len(n)                       # flip every subject
  S_ctrl <- S[seq_len(min(N_CTRL, n))]
  out_rows <- list(); subj_rows <- list()

  for (li in seq_along(LEARNERS)) {
    ltype   <- LEARNERS[li]
    t0      <- proc.time()[["elapsed"]]
    hp      <- compute_hyperparams(ltype, n)
    cv_seed <- iter_seed + 10L + li

    cv_pred <- function(dl, folds, level) {   # RNG reset before every CV run
      set.seed(cv_seed)
      res <- suppressWarnings(run_cv(dl, ltype, cond$predictor_set, p_F, p_L,
                                     folds, hyperparams = hp, fold_level = level))
      res$prob_pred[match(seq_len(n), as.integer(res$subject_id))]
    }
    flip_rows <- function(s) { dl <- data_long; r <- dl$subject_id == s; dl$Y[r] <- 1 - dl$Y[r]; dl }
    gi_from <- function(yhat0, yhat_flip, s)
      if (y[s] == 1) yhat0[s] - yhat_flip[s] else yhat_flip[s] - yhat0[s]

    yhat_naive <- cv_pred(data_long, folds_naive, "row")
    det_diff   <- max(abs(cv_pred(data_long, folds_naive, "row") - yhat_naive))
    yhat_subj  <- cv_pred(data_long, folds_subject, "subject")

    set.seed(cv_seed)
    full_fit  <- suppressWarnings(fit_learner(data_long, ltype, cond$predictor_set,
                                              p_F, p_L, hyperparams = hp))
    pred_ext  <- .predict_subject_level(full_fit, test_long)
    brier_ext <- mean((pred_ext$prob_pred - pred_ext$Y)^2)
    auc_ext   <- auroc(pred_ext$prob_pred, pred_ext$Y)

    brier_naive <- mean((yhat_naive - y)^2)
    brier_subj  <- mean((yhat_subj  - y)^2)
    T_naive <- mean(pvar + (p_true - yhat_naive)^2)   # expected Brier, same predictors
    T_subj  <- mean(pvar + (p_true - yhat_subj)^2)

    G <- vapply(S, function(s)
      gi_from(yhat_naive, cv_pred(flip_rows(s), folds_naive, "row"), s), numeric(1))
    G_ctrl <- vapply(S_ctrl, function(s)
      gi_from(yhat_subj, cv_pred(flip_rows(s), folds_subject, "subject"), s), numeric(1))

    auc_naive <- auroc(yhat_naive, y); auc_subj <- auroc(yhat_subj, y)

    out_rows[[li]] <- data.frame(
      cond_id = cond$cond_id, label = cond$label, arm = cond$arm,
      predictor_set = cond$predictor_set, ICC = cond$ICC, rho = cond$rho,
      n = n, R2_total = cond$R2_total, T = T_CONST, iteration = iter_id, learner = ltype,
      prevalence = mean(y),
      brier_naive = brier_naive, brier_subj = brier_subj, brier_ext = brier_ext,
      T_naive = T_naive, T_subj = T_subj,
      O_same_naive = T_naive - brier_naive,
      O_same_subj  = T_subj  - brier_subj,
      C_hat        = 2 * mean(pvar * G),
      Delta        = brier_subj - brier_naive,      # observed partitioning gap
      est_err_diff = T_naive - T_subj,              # = mean[(p-yN)^2 - (p-yS)^2]
      ext_opt_naive = brier_ext - brier_naive,
      ext_remainder = brier_ext - T_naive,
      auc_naive = auc_naive, auc_subj = auc_subj, auc_ext = auc_ext,
      auc_opt_naive = auc_naive - auc_ext, auc_opt_subj = auc_subj - auc_ext,
      nn_match_rate = nn_rate,
      mean_G = mean(G), mean_G_int = mean(G_int), sd_G = sd(G), median_G = median(G), max_G = max(G),
      frac_G_neg = mean(G < -1e-10),
      G_ctrl_maxabs = max(abs(G_ctrl)), det_diff = det_diff,
      runtime_sec = proc.time()[["elapsed"]] - t0,
      stringsAsFactors = FALSE)

    subj_rows[[li]] <- data.frame(
      cond_id = cond$cond_id, iteration = iter_id, learner = ltype, subject = S,
      y = y, p_true = p_true, yhat_naive = yhat_naive, yhat_subj = yhat_subj,
      G = G, stringsAsFactors = FALSE)
  }
  list(summary = do.call(rbind, out_rows), subjects = do.call(rbind, subj_rows))
}

# =============================================================================
# RUN (parallel, in chunks so progress prints; per-task checkpoints)
# =============================================================================
stopifnot(file.exists(file.path(REPO_DIR, c("dgm.R", "learners.R", "cv_strategies.R"))))
ckpt_dir <- file.path(OUT_DIR, "iters")
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

tasks <- expand.grid(cond_id = conditions$cond_id, iter_id = seq_len(N_ITER))
tasks$file <- file.path(ckpt_dir, sprintf("c%02d_i%03d.rds", tasks$cond_id, tasks$iter_id))
tasks$cost <- conditions$T[tasks$cond_id]^1.3             # rough cost, T=30 first
tasks <- tasks[order(-tasks$cost, tasks$iter_id, tasks$cond_id), ]
todo  <- if (RESUME) tasks[!file.exists(tasks$file), ] else tasks
cat(sprintf("G_i validation extension [%s]: %d conditions x %d iterations; %d of %d tasks to run on %d workers\n",
            RUN_MODE, nrow(conditions), N_ITER, nrow(todo), nrow(tasks), N_WORKERS))
cat("Output:", OUT_DIR, "\n")

run_task <- function(k) {
  tk   <- todo[k, ]
  cond <- conditions[conditions$cond_id == tk$cond_id, ]
  res  <- tryCatch(run_gi_iteration(cond, tk$iter_id),
                   error = function(e) list(error = conditionMessage(e),
                                            cond_id = tk$cond_id, iteration = tk$iter_id))
  saveRDS(res, tk$file)
  invisible(NULL)
}

t_start <- Sys.time()
if (nrow(todo) > 0) {
  cl <- parallel::makeCluster(N_WORKERS)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("REPO_DIR", "MASTER_SEED", "K_FOLDS",
                                "N_TEST", "N_CTRL", "LEARNERS", "conditions", "todo",
                                "run_gi_iteration", "auroc", "nn_match_rate"))
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({ library(glmnet); library(xgboost) })
    source(file.path(REPO_DIR, "dgm.R"))
    source(file.path(REPO_DIR, "learners.R"))
    source(file.path(REPO_DIR, "cv_strategies.R"))
    NULL
  })
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (N_WORKERS * 2)))
  done <- 0L
  for (ch in chunks) {
    invisible(parallel::parLapplyLB(cl, ch, run_task))
    done <- done + length(ch)
    el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
    cat(sprintf("[%s] %d / %d tasks done, %.1f min elapsed, ~%.1f min left (rough)\n",
                format(Sys.time(), "%H:%M"), done, nrow(todo), el,
                el / sum(todo$cost[seq_len(done)]) * sum(todo$cost[-seq_len(done)])))
    flush.console()
  }
  parallel::stopCluster(cl); on.exit()
}
cat(sprintf("Run time this session: %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

# =============================================================================
# COMBINE AND SUMMARIZE
# =============================================================================
all_res <- lapply(tasks$file[file.exists(tasks$file)], readRDS)
is_err  <- vapply(all_res, function(r) !is.null(r$error), logical(1))
if (any(is_err)) {
  cat(sprintf("\n%d task(s) FAILED; first messages:\n", sum(is_err)))
  print(head(do.call(rbind, lapply(all_res[is_err], as.data.frame)), 10))
}
iter_df <- do.call(rbind, lapply(all_res[!is_err], `[[`, "summary"))
subj_df <- do.call(rbind, lapply(all_res[!is_err], `[[`, "subjects"))
iter_df <- iter_df[order(iter_df$cond_id, iter_df$learner, iter_df$iteration), ]
write.csv(iter_df, file.path(OUT_DIR, "gi_ext_iterations.csv"), row.names = FALSE)
saveRDS(subj_df, file.path(OUT_DIR, "gi_ext_subject_G.rds"))

mcse <- function(x) if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_
grp  <- split(iter_df, list(iter_df$cond_id, iter_df$learner), drop = TRUE)
cond_sum <- do.call(rbind, lapply(grp, function(d) {
  dif <- d$O_same_naive - d$C_hat
  data.frame(
    cond_id = d$cond_id[1], label = d$label[1], arm = d$arm[1], learner = d$learner[1],
    n_iter = nrow(d),
    O_same_naive = mean(d$O_same_naive), C_hat = mean(d$C_hat),
    diff = mean(dif), diff_mcse = mcse(dif), diff_z = mean(dif) / mcse(dif),
    O_same_subj = mean(d$O_same_subj), O_same_subj_mcse = mcse(d$O_same_subj),
    Delta = mean(d$Delta), est_err_diff = mean(d$est_err_diff),
    ratio_Chat_Delta = mean(d$C_hat) / mean(d$Delta),
    ext_opt_naive = mean(d$ext_opt_naive), ext_remainder = mean(d$ext_remainder),
    auc_naive = mean(d$auc_naive), auc_subj = mean(d$auc_subj), auc_ext = mean(d$auc_ext),
    auc_opt_naive = mean(d$auc_opt_naive), auc_opt_subj = mean(d$auc_opt_subj),
    nn_match_rate = mean(d$nn_match_rate),
    T = d$T[1], mean_G = mean(d$mean_G), mean_G_mcse = mcse(d$mean_G),
    E_G_pred = conditions$E_G_pred[conditions$cond_id == d$cond_id[1]],
    ratio_G_pred = mean(d$mean_G) / conditions$E_G_pred[conditions$cond_id == d$cond_id[1]],
    mean_G_int = mean(d$mean_G_int), mean_G_int_mcse = mcse(d$mean_G_int),
    E_G_int = conditions$E_G_int[conditions$cond_id == d$cond_id[1]],
    frac_G_neg = mean(d$frac_G_neg),
    max_G_ctrl = max(d$G_ctrl_maxabs), max_det_diff = max(d$det_diff),
    mean_runtime_sec = mean(d$runtime_sec), stringsAsFactors = FALSE)
}))
cond_sum <- cond_sum[order(cond_sum$cond_id, cond_sum$learner), ]
rownames(cond_sum) <- NULL
write.csv(cond_sum, file.path(OUT_DIR, "gi_ext_condsummary.csv"), row.names = FALSE)

writeLines(c(capture.output(sessionInfo()),
             sprintf("RUN_MODE=%s MASTER_SEED=%d N_ITER=%d T=per condition K=%d N_TEST=%d",
                     RUN_MODE, MASTER_SEED, N_ITER, K_FOLDS, N_TEST)),
           file.path(OUT_DIR, "gi_ext_sessionInfo.txt"))
gitrev <- tryCatch(system2("git", c("-C", shQuote(REPO_DIR), "rev-parse", "--short", "HEAD"),
                           stdout = TRUE, stderr = FALSE), error = function(e) "no git")
if (!length(gitrev) || !is.null(attr(gitrev, "status"))) gitrev <- "not a git repository"
writeLines(c(paste("script:", SCRIPT_NAME), paste("run mode:", RUN_MODE),
             paste("run date:", Sys.time()), paste("repo commit:", paste(gitrev, collapse = " ")),
             "manuscript: SiM (mixed predictors)"),
           file.path(OUT_DIR, "run_info.txt"))

# ---- Console summary ----------------------------------------------------------
cat("\n=== Checks (both should be 0) ===\n")
cat(sprintf("Max |G_i| under subject-level CV: %.3g    Max determinism difference: %.3g\n",
            max(iter_df$G_ctrl_maxabs), max(iter_df$det_diff)))
cat(sprintf("Failed tasks: %d\n", sum(is_err)))

op <- options(width = 200)
cat("\n=== Identity and decomposition (Brier scale) ===\n")
print(format(cond_sum[, c("label", "learner", "n_iter", "O_same_naive", "C_hat", "diff_z",
                          "O_same_subj", "Delta", "est_err_diff", "ratio_Chat_Delta")],
             digits = 3), row.names = FALSE)
cat("\n=== Proposition 1 and the exact intercept-only case ===\n")
print(format(cond_sum[, c("label", "learner", "T", "mean_G", "mean_G_mcse", "E_G_pred", "ratio_G_pred",
                          "mean_G_int", "E_G_int")], digits = 4), row.names = FALSE)
cat("\n=== External bridge, AUROC, matching rate ===\n")
print(format(cond_sum[, c("label", "learner", "ext_opt_naive", "ext_remainder",
                          "auc_opt_naive", "auc_opt_subj", "nn_match_rate", "mean_G")],
             digits = 3), row.names = FALSE)

if (RUN_MODE == "shakedown") {
  per_task <- tapply(iter_df$runtime_sec, iter_df$cond_id, sum) / tapply(iter_df$iteration, iter_df$cond_id, length) * 2
  proj_h <- sum(per_task) * N_ITER_FULL / N_WORKERS / 3600
  cat(sprintf("\n=== Projection for the full run (%d iterations, %d workers): about %.1f hours ===\n",
              N_ITER_FULL, N_WORKERS, proj_h))
  cat("(Based on per-task learner runtimes; data generation adds a little.)\n")
  cat("Note: with 2 iterations, diff_z and MCSE values are not meaningful; check only for\n",
      "errors, zero controls, and plausible magnitudes.\n", sep = "")
}
options(op)
