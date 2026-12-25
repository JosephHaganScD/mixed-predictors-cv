###############################################################################
# make_release_v1.R  Assemble the clean release copy of the repository.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: copy the files that produced the manuscript results from the
#   working folder (REPO_DIR) into a new clean folder and zip it, for the
#   GitHub release v1.0.0. The working folder is not changed in any way.
#   Superseded scripts, old copies (local/, figures/), workspace files, notes,
#   console logs, raw results and config_local.R are deliberately left out.
# Inputs : files listed in KEEP_ROOT and KEEP_SCRIPTS below, from REPO_DIR.
# Outputs (RESULTS_ROOT/make_release_v1/):
#   mixed-predictors-cv/            the clean release folder
#   mixed-predictors-cv_release.zip the same folder zipped (send this to Claude)
#   MANIFEST.csv                    file list with sizes and MD5 checksums
#   release_check.txt, run_info.txt, sessionInfo.txt
# Run: source("scripts/make_release_v1.R") with the repo open as an RStudio
#   project. Nothing in this file is edited. Rerunning replaces the release
#   folder and zip (they are copies; the working folder is untouched).
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-25)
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
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")

SCRIPT_NAME <- "make_release_v1"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
REL <- file.path(OUT_DIR, "mixed-predictors-cv")
ZIP <- file.path(OUT_DIR, "mixed-predictors-cv_release.zip")

# ---- Files in the release -------------------------------------------------------
KEEP_ROOT <- c(                       # main factorial and supplementary analyses (July to October 2026)
  "dgm.R", "learners.R", "cv_strategies.R", "metrics.R", "simulate.R", "io_retry.R",
  "check_packages.R", "run_simulation.R", "run_supplemental.R",
  "supplementary_tables_S1_S10.R", "r2_robustness_check.R", "s11_between_iteration_intervals.R",
  "7-19-26_categorical_fixed_arm_3.R", "7-19-26_fingerprint_stability.R",
  "7-19-26_mixed_fingerprint_stability.R", "7-19-26_penalty_sensitivity_4.R",
  "9-10-26_simmm_results_graphs_revised.R",
  "categorical_results.csv", "fingerprint_stability_summary.csv",
  "mixed_fingerprint_stability.csv", "penalty_results.csv", "sim_summary_v8.csv",
  "config_local_TEMPLATE.R", ".gitignore")
KEEP_SCRIPTS <- c(                    # generalized leverage, pooled AUROC, and ROP reruns (December 2026)
  "gi_validation_v1.R", "gi_validation_ext_v1.R", "gi_results_v1_1.R", "gi_approx_table_v1.R",
  "gi_ext_table_v1.R", "gi_rop_v1_1.R", "gi_rop_summary_v1.R",
  "rop_common_v1.R", "rop_tier1_analysis_v2.R", "rop_tier2_sensitivity_v2.R",
  "run_rop_reruns_v1.R", "rop_tables_figure_v1.R",
  "diag_05_pooled_auroc_sim_v1.R", "diag_05b_pooled_auroc_rop_v1.R", "diag05_table_v1.R",
  "make_release_v1.R")

src <- c(file.path(REPO_DIR, KEEP_ROOT), file.path(REPO_DIR, "scripts", KEEP_SCRIPTS))
dst <- c(KEEP_ROOT, file.path("scripts", KEEP_SCRIPTS))
missing <- dst[!file.exists(src)]
if (length(missing)) stop("These files were not found in the working folder:\n  ",
                          paste(missing, collapse = "\n  "), "\nNothing was copied.")

# ---- Build the release folder --------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (dir.exists(REL)) unlink(REL, recursive = TRUE)
dir.create(file.path(REL, "scripts"), recursive = TRUE)
ok <- file.copy(src, file.path(REL, dst), copy.date = TRUE)
stopifnot(all(ok))

man <- data.frame(path = dst, bytes = file.size(file.path(REL, dst)),
                  md5 = unname(tools::md5sum(file.path(REL, dst))), stringsAsFactors = FALSE)
stopifnot(identical(man$md5, unname(tools::md5sum(src))))   # copies match the working files
write.csv(man, file.path(OUT_DIR, "MANIFEST.csv"), row.names = FALSE)

# ---- Checks on the release copy -------------------------------------------------
r_rel <- dst[grepl("\\.R$", dst) & dst != "config_local_TEMPLATE.R"]
chk <- do.call(rbind, lapply(r_rel, function(f) {
  code <- sub("#.*$", "", readLines(file.path(REL, f), warn = FALSE, encoding = "UTF-8"))
  pd <- tryCatch(getParseData(parse(file.path(REL, f), encoding = "UTF-8", keep.source = TRUE)), error = function(e) NULL)
  data.frame(file = f,
             hardcoded = sum(grepl("[\"'](?:[A-Za-z]:[/\\\\]|/Users/)", code, perl = TRUE)),
             setwd = if (is.null(pd)) NA else sum(pd$token == "SYMBOL_FUNCTION_CALL" & pd$text == "setwd"),
             parses = !is.null(pd))
}))
leaks <- list.files(REL, recursive = TRUE, all.files = TRUE)
leaks <- leaks[grepl("config_local\\.R$|\\.RData$|\\.Rhistory$|\\.rds$", leaks)]

if (file.exists(ZIP)) file.remove(ZIP)
zip::zip(ZIP, files = "mixed-predictors-cv", recurse = TRUE, root = OUT_DIR)

s <- c(sprintf("Release folder: %s", REL),
       sprintf("Files: %d (%d root, %d scripts/), %.2f MB; zip %.2f MB", nrow(man),
               length(KEEP_ROOT), length(KEEP_SCRIPTS), sum(man$bytes) / 2^20, file.size(ZIP) / 2^20),
       sprintf("Copies identical to working files (MD5): %s", TRUE),
       sprintf("Not parseable: %s", paste(chk$file[!chk$parses], collapse = ", ")),
       sprintf("Forbidden files present (config_local.R, .RData, .Rhistory, .rds): %s",
               if (length(leaks)) paste(leaks, collapse = ", ") else "none"),
       "Files with hard-coded paths or setwd() (expected: the July legacy scripts only):",
       paste0("  ", chk$file[chk$hardcoded > 0 | chk$setwd > 0],
              " (paths ", chk$hardcoded[chk$hardcoded > 0 | chk$setwd > 0],
              ", setwd ", chk$setwd[chk$hardcoded > 0 | chk$setwd > 0], ")"))
writeLines(s, file.path(OUT_DIR, "release_check.txt"))
cat(s, sep = "\n")

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("source:", REPO_DIR), paste("files:", nrow(man)),
             "manuscript: SiM (mixed predictors)"), file.path(OUT_DIR, "run_info.txt"))
cat("\nSend this file to Claude:", ZIP, "\n")
