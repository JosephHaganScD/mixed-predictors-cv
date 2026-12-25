###############################################################################
# diag_05_pooled_auroc_sim_v1.R  Pooled cross-validated AUROC pessimism:
# training-size effect versus pooling (ranking) effect, simulation part.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper
# (but the result bears on the DPR residual discrepancy; see tracker).
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose
#   The manuscript attributes negative subject-level AUROC optimism to
#   training-size pessimism (Section 2.3). A pre-submission review pointed out
#   a second source: pooling held-out predictions from different fold models
#   biases a pooled AUROC downward even without any subject overlap (the
#   extreme case is an intercept-only model under LOCO, whose pooled AUROC is
#   0). This script separates the two in fixed-only (Arm A type) conditions:
#     AUROC_ext      external AUROC of the model fitted to 100% of subjects
#     AUROC_ext90    mean external AUROC of the 10 subject-level fold models
#                    (each trained on ~90% of subjects): training size only
#     AUROC_pooled   pooled subject-level 10-fold CV AUROC (as in the paper)
#     AUROC_within   mean of within-fold AUROCs (folds with both classes)
#     AUROC_loco     pooled leave-one-cluster-out AUROC
#     AUROC_lpo      leave-pair-out AUROC (each event-nonevent pair held out
#                    together; all pairs at n = 50, LPO_PAIRS_MAX random pairs
#                    otherwise)
#   Training-size effect = AUROC_ext90 - AUROC_ext.
#   Pooling effect (10-fold) = AUROC_pooled - AUROC_ext90.
#   LOCO pooling effect ~ AUROC_loco - AUROC_ext (training size ~ (n-1)/n).
#   Brier counterparts (subject-level CV and LOCO vs external) are recorded to
#   show that the Brier score is not affected in the same way.
#   A built-in check confirms the intercept-only LOCO AUROC is 0 and LPO 0.5.
#
# Design: fixed-only, p_F in {2, 5}, R2_total in {0, 0.05, 0.30},
#   n in {50, 200}; 12 conditions x 200 iterations x 2 learners; T = 30,
#   prevalence 0.48, learners and hyperparameters as in the manuscript
#   (learners.R). R2_total = 0 is the null-signal case (true AUROC 0.5).
#
# Run modes (RUN_MODE in config_local.R; default "shakedown"):
#   "shakedown": 2 iterations per condition (minutes), projects full run time.
#   "full": 200 iterations per condition. Both resume from checkpoints.
# Before running: nothing in this file is edited. config_local.R supplies
#   REPO_DIR (and optionally RESULTS_ROOT, RUN_MODE). With the repo open as an
#   RStudio project: source("scripts/diag_05_pooled_auroc_sim_v1.R").
# Inputs : dgm.R, learners.R, cv_strategies.R (repo root)
# Outputs (RESULTS_ROOT/diag_05_pooled_auroc_sim_v1/<mode>/):
#   diag05_iterations.csv, diag05_condsummary.csv, diag05_summary.txt,
#   run_info.txt, sessionInfo.txt, iters/ (checkpoints)
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-24)
###############################################################################

find_config <- function() {
  starts <- unique(c(getwd(),
    tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL),
    tryCatch(dirname(rstudioapi::getSourceEditorContext()$path), error = function(e) NULL)))
  for (d in starts) {
    d <- normalizePath(d, winslash = "/", mustWork = FALSE)
    for (k in 1:4) {
      f <- file.path(d, "config_local.R")
      if (file.exists(f)) return(f)
      d <- dirname(d)
    }
  }
  stop("config_local.R not found. Open the repo as an RStudio project.")
}
source(find_config())
stopifnot(exists("REPO_DIR"), dir.exists(REPO_DIR))
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
if (!exists("RUN_MODE"))     RUN_MODE <- "shakedown"
stopifnot(RUN_MODE %in% c("shakedown", "full"))
SCRIPT_NAME <- "diag_05_pooled_auroc_sim_v1"
OUT_DIR     <- file.path(RESULTS_ROOT, SCRIPT_NAME, RUN_MODE)

# ---------------------------------------------------------------- settings
N_ITER        <- if (RUN_MODE == "full") 200L else 2L
N_ITER_FULL   <- 200L
MASTER_SEED   <- 20261224L
N_WORKERS     <- max(1L, parallel::detectCores() - 2L)
T_CONST       <- 30L
K_FOLDS       <- 10L
N_TEST        <- 5000L
LPO_PAIRS_MAX <- 400L        # random event-nonevent pairs when n > 50
LEARNERS      <- if (exists("DIAG05_LEARNERS")) DIAG05_LEARNERS else c("ridge_linear", "xgboost")

conditions <- expand.grid(p_F = c(2L, 5L), R2_total = c(0, 0.05, 0.30), n = c(50L, 200L))
conditions$cond_id <- seq_len(nrow(conditions))
conditions$label   <- with(conditions, sprintf("fixed_pF%d_R2%.2f_n%d", p_F, R2_total, n))

# ---------------------------------------------------------------- helpers
auroc <- function(p, y) {                     # Mann-Whitney, ties count 1/2
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
subj_pred <- function(fit, dl) {              # subject-level prediction (row mean)
  s <- .predict_subject_level(fit, dl)
  s[match(as.character(sort(unique(dl$subject_id))), s$subject_id), ]
}

run_diag_iteration <- function(cond, iter_id) {
  iter_seed <- MASTER_SEED + cond$cond_id * 1000000L + iter_id * 100L
  n <- cond$n; p_F <- cond$p_F
  betas <- compute_signal_allocation(cond$R2_total, "NA", p_F, 0L, T_const = T_CONST)
  alpha <- calibrate_intercept(betas$beta_F, betas$beta_L, p_F, 0L, ICC = 0.5, rho = 0.5,
                               T_const = T_CONST, target_prev = 0.48, seed = iter_seed + 1L)
  dl <- generate_cohort(n, T_CONST, p_F, 0L, betas$beta_F, betas$beta_L, ICC = 0.5,
                        rho = 0.5, alpha = alpha, seed = iter_seed + 2L)$data_long
  test_long <- generate_test_cohort(N_TEST, T_CONST, p_F, 0L, betas$beta_F, betas$beta_L,
                                    ICC = 0.5, rho = 0.5, alpha = alpha,
                                    seed = iter_seed + 3L)$data_long
  ids <- sort(unique(dl$subject_id))
  y   <- as.numeric(tapply(dl$Y, dl$subject_id, function(v) v[1L])[as.character(ids)])
  if (sum(y) < 3L || sum(1 - y) < 3L) stop("Degenerate dataset: events = ", sum(y))
  folds <- make_subject_folds(dl, K = K_FOLDS, seed = iter_seed + 4L)
  sfold <- tapply(folds, dl$subject_id, function(v) v[1L])[as.character(ids)]

  out <- list()
  for (li in seq_along(LEARNERS)) {
    lt <- LEARNERS[li]; hp <- compute_hyperparams(lt, n); s0 <- iter_seed + 10L * li
    fitf <- function(d, seed) { set.seed(seed); suppressWarnings(fit_learner(d, lt, "fixed_only", p_F, 0L, hyperparams = hp)) }

    full <- fitf(dl, s0)
    ext  <- subj_pred(full, test_long)
    auc_ext <- auroc(ext$prob_pred, ext$Y); brier_ext <- mean((ext$prob_pred - ext$Y)^2)

    # subject-level 10-fold: pooled, within-fold, and fold models on the external cohort
    cvp <- numeric(n); ext90 <- numeric(K_FOLDS); within <- rep(NA_real_, K_FOLDS)
    for (k in seq_len(K_FOLDS)) {
      te_s <- ids[sfold == k]
      fk   <- fitf(dl[!dl$subject_id %in% te_s, ], s0 + k)
      pk   <- subj_pred(fk, dl[dl$subject_id %in% te_s, ])
      cvp[match(pk$subject_id, as.character(ids))] <- pk$prob_pred
      within[k] <- auroc(pk$prob_pred, pk$Y)
      ek <- subj_pred(fk, test_long); ext90[k] <- auroc(ek$prob_pred, ek$Y)
    }
    # LOCO
    lp <- vapply(seq_len(n), function(i)
      subj_pred(fitf(dl[dl$subject_id != ids[i], ], s0 + 100L + i),
                dl[dl$subject_id == ids[i], ])$prob_pred, numeric(1))
    # leave-pair-out
    pairs <- expand.grid(e = which(y == 1), c = which(y == 0))
    if (n > 50L && nrow(pairs) > LPO_PAIRS_MAX) {
      set.seed(iter_seed + 6L); pairs <- pairs[sample(nrow(pairs), LPO_PAIRS_MAX), ]
    }
    win <- vapply(seq_len(nrow(pairs)), function(j) {
      hold <- ids[c(pairs$e[j], pairs$c[j])]
      pr <- subj_pred(fitf(dl[!dl$subject_id %in% hold, ], s0 + 10000L + j),
                      dl[dl$subject_id %in% hold, ])
      pe <- pr$prob_pred[pr$subject_id == as.character(hold[1])]
      pc <- pr$prob_pred[pr$subject_id == as.character(hold[2])]
      (pe > pc) + 0.5 * (pe == pc)
    }, numeric(1))

    out[[li]] <- data.frame(cond_id = cond$cond_id, label = cond$label, p_F = p_F,
      R2_total = cond$R2_total, n = n, iteration = iter_id, learner = lt, prevalence = mean(y),
      auc_ext = auc_ext, auc_ext90 = mean(ext90), auc_pooled = auroc(cvp, y),
      auc_within = mean(within, na.rm = TRUE), n_within_folds = sum(!is.na(within)),
      auc_loco = auroc(lp, y), auc_lpo = mean(win), n_lpo_pairs = length(win),
      brier_ext = brier_ext, brier_subj = mean((cvp - y)^2), brier_loco = mean((lp - y)^2),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------- built-in check
intercept_only_check <- function() {
  y <- rep(c(1, 0), c(48, 52))                         # the reviewer's example
  loco <- vapply(seq_along(y), function(i) mean(y[-i]), 0)
  pr <- expand.grid(e = which(y == 1), c = which(y == 0))
  lpo <- mean(apply(pr, 1, function(r) { m <- mean(y[-r]); pe <- m; pc <- m
                                          (pe > pc) + 0.5 * (pe == pc) }))
  c(loco = auroc(loco, y), lpo = lpo)
}

# ---------------------------------------------------------------- run
stopifnot(file.exists(file.path(REPO_DIR, c("dgm.R", "learners.R", "cv_strategies.R"))))
ckpt <- file.path(OUT_DIR, "iters"); dir.create(ckpt, recursive = TRUE, showWarnings = FALSE)
chk <- intercept_only_check()
cat(sprintf("Intercept-only check (100 subjects, 48 events): LOCO AUROC = %.3f (expect 0), LPO = %.3f (expect 0.5)\n",
            chk["loco"], chk["lpo"]))
stopifnot(abs(chk["loco"]) < 1e-12, abs(chk["lpo"] - 0.5) < 1e-12)

tasks <- expand.grid(cond_id = conditions$cond_id, iter_id = seq_len(N_ITER))
tasks$file <- file.path(ckpt, sprintf("c%02d_i%03d.rds", tasks$cond_id, tasks$iter_id))
tasks$cost <- conditions$n[tasks$cond_id]^1.5
tasks <- tasks[order(-tasks$cost, tasks$iter_id), ]
todo  <- tasks[!file.exists(tasks$file), ]
cat(sprintf("diag_05 [%s]: %d conditions x %d iterations, learners: %s; %d of %d tasks to run on %d workers\nOutput: %s\n",
            RUN_MODE, nrow(conditions), N_ITER, paste(LEARNERS, collapse = ", "),
            nrow(todo), nrow(tasks), N_WORKERS, OUT_DIR))

run_task <- function(k) {
  tk <- todo[k, ]
  res <- tryCatch(run_diag_iteration(conditions[conditions$cond_id == tk$cond_id, ], tk$iter_id),
                  error = function(e) list(error = conditionMessage(e), cond_id = tk$cond_id,
                                           iteration = tk$iter_id))
  saveRDS(res, tk$file); invisible(NULL)
}
t0 <- Sys.time()
if (nrow(todo) > 0) {
  cl <- parallel::makeCluster(N_WORKERS)
  parallel::clusterExport(cl, c("REPO_DIR", "MASTER_SEED", "T_CONST", "K_FOLDS", "N_TEST",
                                "LPO_PAIRS_MAX", "LEARNERS", "conditions", "todo",
                                "run_diag_iteration", "auroc", "subj_pred"), envir = environment())
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({ library(glmnet); if (requireNamespace("xgboost", quietly = TRUE)) library(xgboost) })
    source(file.path(REPO_DIR, "dgm.R")); source(file.path(REPO_DIR, "learners.R"))
    source(file.path(REPO_DIR, "cv_strategies.R")); NULL
  })
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (N_WORKERS * 2)))
  done <- 0L
  for (ch in chunks) {
    invisible(parallel::parLapplyLB(cl, ch, run_task)); done <- done + length(ch)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("[%s] %d / %d tasks, %.1f min elapsed, ~%.1f min left\n", format(Sys.time(), "%H:%M"),
                done, nrow(todo), el, el / sum(todo$cost[seq_len(done)]) * sum(todo$cost[-seq_len(done)])))
    flush.console()
  }
  parallel::stopCluster(cl)
}
el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("Run time this session: %.1f min\n", el))
if (RUN_MODE == "shakedown" && nrow(todo) > 0)
  cat(sprintf("Projected full run (%d iterations): ~%.0f min\n", N_ITER_FULL, el * N_ITER_FULL / N_ITER))

# ---------------------------------------------------------------- summarize
res <- lapply(tasks$file[file.exists(tasks$file)], readRDS)
err <- vapply(res, function(r) !is.null(r$error), logical(1))
if (any(err)) { cat(sprintf("%d task(s) failed; first:\n", sum(err))); print(head(do.call(rbind, lapply(res[err], as.data.frame)))) }
it <- do.call(rbind, res[!err])
write.csv(it, file.path(OUT_DIR, "diag05_iterations.csv"), row.names = FALSE)

it$train_size_eff <- it$auc_ext90 - it$auc_ext
it$pool_eff_10f   <- it$auc_pooled - it$auc_ext90
it$opt_pooled     <- it$auc_pooled - it$auc_ext
it$opt_within     <- it$auc_within - it$auc_ext
it$opt_loco       <- it$auc_loco - it$auc_ext
it$opt_lpo        <- it$auc_lpo - it$auc_ext
it$brier_opt_subj <- it$brier_ext - it$brier_subj
it$brier_opt_loco <- it$brier_ext - it$brier_loco
vars <- c("auc_ext", "train_size_eff", "pool_eff_10f", "opt_pooled", "opt_within",
          "opt_loco", "opt_lpo", "brier_opt_subj", "brier_opt_loco")
keys <- unique(it[, c("cond_id", "label", "p_F", "R2_total", "n", "learner")])
cs <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  d <- merge(it, keys[i, ])
  m <- vapply(vars, function(v) mean(d[[v]], na.rm = TRUE), 0)
  se <- vapply(vars, function(v) sd(d[[v]], na.rm = TRUE) / sqrt(sum(!is.na(d[[v]]))), 0)
  cbind(keys[i, ], n_iter = nrow(d), as.data.frame(t(m)), setNames(as.data.frame(t(se)), paste0(vars, "_mcse")))
}))
cs <- cs[order(cs$learner, cs$n, cs$p_F, cs$R2_total), ]
write.csv(cs, file.path(OUT_DIR, "diag05_condsummary.csv"), row.names = FALSE)

sink(file.path(OUT_DIR, "diag05_summary.txt"), split = TRUE)
cat(sprintf("diag_05 pooled AUROC pessimism [%s], %s\n", RUN_MODE, Sys.time()))
cat(sprintf("Intercept-only check: LOCO %.3f, LPO %.3f\n\n", chk["loco"], chk["lpo"]))
cat("Mean over iterations (AUROC units unless Brier). train = ext90 - ext; pool = pooled - ext90;\n",
    "opt_* = estimator - ext (subject-level pooled 10-fold, mean within-fold, LOCO, LPO)\n\n", sep = "")
print(format(cs[, c("learner", "n", "p_F", "R2_total", "n_iter", vars)], digits = 3), row.names = FALSE)
sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()), paste("mode:", RUN_MODE),
             paste("R:", R.version.string), paste("iterations:", N_ITER),
             paste("learners:", paste(LEARNERS, collapse = ", ")),
             "manuscript: SiM (mixed predictors)"), file.path(OUT_DIR, "run_info.txt"))
cat("Done. Send diag05_summary.txt (and diag05_condsummary.csv).\n")
