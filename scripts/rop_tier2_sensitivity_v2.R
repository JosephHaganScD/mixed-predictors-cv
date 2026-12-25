###############################################################################
# rop_tier2_sensitivity_v2.R  Tier 2 ROP sensitivity illustration: minimal
# fixed set (BWGT + GA) with longitudinal variants V1, V2 (matched to the
# simulated (p_F, p_L) = (2, 2) condition) and V3 (p_L = 3, unmatched,
# supplementary only); penalized LR and XGBoost; naive / subject / LOCO CV.
# Mixed predictors manuscript (Statistics in Medicine), Sections 2.6 and 3.5.
# Repo: mixed-predictors-cv, scripts/. NOT for the DPR paper.
#
# Supersedes rop_tier2_sensitivity_analysis.R (2026-07-02 run, reconstructed
#   from its console log). Same changes as rop_tier1_analysis_v2.R: AUROC
#   orientation fixed, XGBoost subsample/colsample 0.8, min_child_weight from
#   the full subject count, config_local paths, seeded LOCO, tidy outputs.
#   Design unchanged: complete cases on all Tier 2 variables (101 subjects;
#   no Apgar needed), 2 outcomes, 50 fold repeats, seeds r = 1..50.
#   Severe ROP (15 events) estimates are unstable; interpret with caution.
#
# Inputs : config_local.R (ROP_DATA_FILE), scripts/rop_common_v1.R
# Outputs: <RESULTS_ROOT>/rop_tier2_sensitivity_v2/
#   rop_tier2_log.txt, rop_tier2_summary.csv, rop_tier2_results.rds,
#   run_info.txt, sessionInfo.txt
# Run    : source("scripts/rop_tier2_sensitivity_v2.R") from the ALL FILES project
# Runtime: about 20 to 30 minutes (single core).
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 2 (2026-12-09)
###############################################################################

common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])

SCRIPT_NAME <- "rop_tier2_sensitivity_v2"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
N_REPS <- 50L; K_FOLDS <- 10L

fixed_reduced <- c("BWGT", "GA")
long_variants <- list(V1 = c("Avg_FiO2", "Severe_Hypoxemia__"),
                      V2 = c("Avg_FiO2", "Avg_SpO2"),
                      V3 = c("Avg_FiO2", "Avg_SpO2", "Severe_Hypoxemia__"))

log_file <- file.path(OUT_DIR, "rop_tier2_log.txt")
sink(log_file, split = TRUE)
tryCatch({
  cat(sprintf("ROP Tier 2 sensitivity analysis v2\n%s\n\n", Sys.time()))
  dat <- load_rop(unique(c(fixed_reduced, unlist(long_variants))))
  n_s <- length(unique(dat$Case_ID))
  cat(sprintf("Rows: %d (%d excluded); subjects: %d\n",
              nrow(dat), attr(dat, "n_excluded_rows"), n_s))
  ev <- function(v) sum(tapply(dat[[v]], dat$Case_ID, max))
  OUTCOMES <- c(any_rop    = sprintf("PRIMARY: Any ROP (%d of %d)", ev("any_rop"), n_s),
                severe_rop = sprintf("SECONDARY: Severe ROP (%d of %d; unstable)",
                                     ev("severe_rop"), n_s))
  first <- !duplicated(dat$Case_ID)
  cat(sprintf("Raw BWGT x GA uniquely identifies %.1f%% of subjects\n",
              100 * mean(table(paste(dat$BWGT[first], dat$GA[first])) == 1L)))
  hp <- compute_hp(n_s)
  cat(sprintf("Hyperparameters (full n = %d): lambda = %.3g, min_child_weight = %d\n",
              n_s, hp$lambda, hp$mcw))
  det <- check_xgb_determinism(as.matrix(dat[, c(fixed_reduced, long_variants$V3)]),
                               dat$any_rop, hp)
  cat(sprintf("XGBoost determinism: same seed max diff = %g (must be 0)\n", det[1]))
  stopifnot(det[1] == 0)

  all_res <- list(); tidy <- list()
  for (lrn in names(FITS)) for (out in names(OUTCOMES)) {
    cat(sprintf("\n========== %s | %s ==========\n", OUTCOMES[[out]], toupper(lrn)))
    resA <- run_config(dat, out, fixed_reduced, sprintf("Fixed BWGT+GA [%s]", lrn),
                       lrn, N_REPS, K_FOLDS)
    tidy <- c(tidy, list(tidy_config(resA, list(variant = "none", arm = "A"))))
    for (v in names(long_variants)) {
      resB <- run_config(dat, out, long_variants[[v]],
                         sprintf("Long %s [%s]", v, lrn), lrn, N_REPS, K_FOLDS)
      resC <- run_config(dat, out, c(fixed_reduced, long_variants[[v]]),
                         sprintf("Mixed %s [%s]", v, lrn), lrn, N_REPS, K_FOLDS)
      cat(sprintf("\n--- %s | %s | %s (%s) ---\n", lrn, out, v,
                  paste(long_variants[[v]], collapse = "+")))
      for (r in list(resA, resB, resC)) print_config(r)
      add <- resA$mean_naive_opt + resB$mean_naive_opt
      cat(sprintf("Additivity (naive): A %+.4f + B %+.4f = %+.4f; C %+.4f; departure %+.4f\n",
                  resA$mean_naive_opt, resB$mean_naive_opt, add, resC$mean_naive_opt,
                  resC$mean_naive_opt - add))
      all_res[[lrn]][[out]][[v]] <- list(A = resA, B = resB, C = resC)
      tidy <- c(tidy, list(tidy_config(resB, list(variant = v, arm = "B")),
                           tidy_config(resC, list(variant = v, arm = "C"))))
    }
  }
  write.csv(do.call(rbind, tidy), file.path(OUT_DIR, "rop_tier2_summary.csv"), row.names = FALSE)
  saveRDS(all_res, file.path(OUT_DIR, "rop_tier2_results.rds"))
  write_run_files(OUT_DIR, SCRIPT_NAME,
                  c(sprintf("subjects: %d", n_s), sprintf("N_REPS: %d", N_REPS),
                    sprintf("xgb determinism same-seed diff: %g", det[1])))
  cat("\nV1 and V2 are the matched-condition comparators; V3 is supplementary only.\n")
  cat(sprintf("Tier 2 complete: %s\nOutputs in: %s\n", Sys.time(), OUT_DIR))
}, finally = sink())
