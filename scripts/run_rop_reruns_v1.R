###############################################################################
# run_rop_reruns_v1.R  Runs the three corrected ROP scripts in one sitting:
#   1. rop_tier1_analysis_v2.R     (Tier 1, about 15 to 25 min)
#   2. rop_tier2_sensitivity_v2.R  (Tier 2, about 20 to 30 min)
#   3. gi_rop_v1_1.R               (G_i illustration, about 10 to 20 min, parallel)
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Each script runs in its own environment and writes its own results folder
#   under RESULTS_ROOT; a failure in one is reported and the next one still runs.
#   Rerunning skips nothing except gi_rop_v1_1 tasks already checkpointed.
# Inputs : config_local.R, scripts/rop_common_v1.R and the three scripts above
# Outputs: <RESULTS_ROOT>/run_rop_reruns_v1/run_log.txt (timings and status)
# Run    : open the ALL FILES project, then source("scripts/run_rop_reruns_v1.R")
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-09)
###############################################################################

common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])
sdir <- dirname(common[file.exists(common)][1])
OUT_DIR <- file.path(RESULTS_ROOT, "run_rop_reruns_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SCRIPTS <- c("rop_tier1_analysis_v2.R", "rop_tier2_sensitivity_v2.R", "gi_rop_v1_1.R")
stopifnot(all(file.exists(file.path(sdir, SCRIPTS))))
log <- character()
for (s in SCRIPTS) {
  t0 <- Sys.time()
  cat(sprintf("\n################ %s  started %s ################\n", s, format(t0, "%H:%M")))
  ok <- tryCatch({ source(file.path(sdir, s), local = new.env()); "OK" },
                 error = function(e) paste("FAILED:", conditionMessage(e)))
  while (sink.number() > 0) sink()                 # release any open log sink
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  log <- c(log, sprintf("%-30s %-8s %6.1f min", s, substr(ok, 1, 60), mins))
  writeLines(c(paste("run date:", Sys.time()), log), file.path(OUT_DIR, "run_log.txt"))
}
cat("\n================ SUMMARY ================\n"); cat(log, sep = "\n")
