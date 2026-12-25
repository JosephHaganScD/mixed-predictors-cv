###############################################################################
# rop_tier1_analysis_v2.R  Tier 1 (primary) ROP empirical illustration:
# full predictor set, penalized LR and XGBoost, naive / subject-level / LOCO CV.
# Mixed predictors manuscript (Statistics in Medicine), Sections 2.6 and 3.5.
# Repo: mixed-predictors-cv, scripts/. NOT for the DPR paper.
#
# Supersedes rop_tier1_full_analysis_xgboost.R (run 2026-07-02 from the
#   console; code preserved in "7-2-26 ROP Tier 1 console.txt"). Changes:
#   (1) AUROC orientation fixed (direction "<"); (2) XGBoost now uses
#   subsample 0.8 and colsample_bytree 0.8 as in the simulation; (3)
#   min_child_weight computed once from the full subject count, as stated in
#   Section 2.3; (4) paths from config_local.R; (5) LOCO seeded; (6) tidy CSV
#   and RDS outputs. Design is otherwise unchanged: 3 configurations (fixed 8,
#   longitudinal 7, mixed 15), 2 outcomes, 50 fold repeats, seeds r = 1..50.
#
# Inputs : config_local.R (ROP_DATA_FILE), scripts/rop_common_v1.R
# Outputs: <RESULTS_ROOT>/rop_tier1_analysis_v2/
#   rop_tier1_log.txt, rop_tier1_summary.csv, rop_tier1_results.rds,
#   run_info.txt, sessionInfo.txt
# Run    : open the ALL FILES project, then source("scripts/rop_tier1_analysis_v2.R")
#          (or run all three reruns with scripts/run_rop_reruns_v1.R)
# Runtime: about 15 to 25 minutes (single core).
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 2 (2026-12-09)
###############################################################################

common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])

SCRIPT_NAME <- "rop_tier1_analysis_v2"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
N_REPS <- 50L; K_FOLDS <- 10L

long_vars  <- c("Avg_FiO2", "Avg_SpO2", "Severe_Hypoxemia__",
                "Amb_Hyperox_", "Iatr_HyperOx_", "Swings", "Tit_Index")
fixed_vars <- c("BWGT", "GA", "AP5", "HISP", "black", "white", "asian", "other")
CONFIGS <- list(A = list(cols = fixed_vars, label = "Arm A: Fixed-only (8)"),
                B = list(cols = long_vars,  label = "Arm B: Longitudinal-only (7)"),
                C = list(cols = c(fixed_vars, long_vars), label = "Arm C: Mixed (15)"))

log_file <- file.path(OUT_DIR, "rop_tier1_log.txt")
sink(log_file, split = TRUE)
tryCatch({
  cat(sprintf("ROP Tier 1 analysis v2 (penalized LR + XGBoost)\n%s\n\n", Sys.time()))
  dat <- load_rop(c(fixed_vars, long_vars))
  n_s <- length(unique(dat$Case_ID))
  cat(sprintf("Rows: %d (%d excluded); subjects: %d; median rows/subject: %g\n",
              nrow(dat), attr(dat, "n_excluded_rows"), n_s, median(table(dat$Case_ID))))
  ev <- function(v) sum(tapply(dat[[v]], dat$Case_ID, max))
  OUTCOMES <- c(any_rop    = sprintf("PRIMARY: Any ROP (%d of %d)", ev("any_rop"), n_s),
                severe_rop = sprintf("SECONDARY: Severe ROP (%d of %d)", ev("severe_rop"), n_s))
  hp <- compute_hp(n_s)
  cat(sprintf("Hyperparameters (full n = %d): lambda = %.3g, min_child_weight = %d\n",
              n_s, hp$lambda, hp$mcw))
  det <- check_xgb_determinism(as.matrix(dat[, c(fixed_vars, long_vars)]), dat$any_rop, hp)
  cat(sprintf("XGBoost determinism: same seed max diff = %g (must be 0); different seed = %.3g\n\n",
              det[1], det[2]))
  stopifnot(det[1] == 0)

  all_res <- list(); tidy <- list()
  for (lrn in names(FITS)) for (out in names(OUTCOMES)) {
    cat(sprintf("\n========== %s | %s ==========\n", OUTCOMES[[out]], toupper(lrn)))
    res <- lapply(CONFIGS, function(cf)
      run_config(dat, out, cf$cols, sprintf("%s [%s]", cf$label, lrn), lrn, N_REPS, K_FOLDS))
    cat(sprintf("\n%-12s  %-11s %7s  %-16s  %7s  %s\n", "Config", "Strategy", "AUROC",
                "95% PI / CI", "Opt.", "95% PI"))
    for (r in res) print_config(r)
    add  <- res$A$mean_naive_opt + res$B$mean_naive_opt
    cat(sprintf("Additivity (naive): A %+.4f + B %+.4f = %+.4f; C %+.4f; departure %+.4f\n",
                res$A$mean_naive_opt, res$B$mean_naive_opt, add,
                res$C$mean_naive_opt, res$C$mean_naive_opt - add))
    all_res[[lrn]][[out]] <- res
    tidy <- c(tidy, lapply(names(res), function(a) tidy_config(res[[a]], list(arm = a))))
  }
  summ <- do.call(rbind, tidy)
  write.csv(summ, file.path(OUT_DIR, "rop_tier1_summary.csv"), row.names = FALSE)
  saveRDS(all_res, file.path(OUT_DIR, "rop_tier1_results.rds"))
  write_run_files(OUT_DIR, SCRIPT_NAME,
                  c(sprintf("subjects: %d", n_s), sprintf("N_REPS: %d", N_REPS),
                    sprintf("xgb determinism same-seed diff: %g", det[1])))
  cat(sprintf("\nTier 1 complete: %s\nOutputs in: %s\n", Sys.time(), OUT_DIR))
}, finally = sink())
