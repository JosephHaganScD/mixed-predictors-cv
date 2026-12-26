###############################################################################
# make_results_archive_v1.R  Assemble the simulation-results deposit for Zenodo.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: gather the simulation outputs cited in the manuscript (iteration-
#   level main factorial results and the December 2026 simulation outputs)
#   into one folder with a README and checksums, and zip it for upload to
#   Zenodo (results DOI). Source folders are only read, never changed.
#   Retinopathy of prematurity (ROP) outputs are deliberately EXCLUDED because
#   they are derived from patient data that cannot be shared.
# Inputs : REPO_DIR/sim_results_v8.csv and sim_summary_v8.csv; optional
#   LEGACY_RESULTS_DIR (July 2026 run folder; default below, skipped if absent);
#   RESULTS_ROOT/<script>/[full/] for the December simulations and tables.
# Outputs (RESULTS_ROOT/make_results_archive_v1/):
#   mixed-predictors-cv_results/            the deposit folder
#   mixed-predictors-cv_results_v1.zip      the same folder zipped (upload this)
#   archive_check.txt, run_info.txt, sessionInfo.txt
# Run: source("scripts/make_results_archive_v1.R") with the repo open as an
#   RStudio project. Nothing in this file is edited.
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
if (!exists("LEGACY_RESULTS_DIR"))
  LEGACY_RESULTS_DIR <- "C:/simulations/mixed predictors/7-9-26/results_v8"

SCRIPT_NAME <- "make_results_archive_v1"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
DEP <- file.path(OUT_DIR, "mixed-predictors-cv_results")
ZIP <- file.path(OUT_DIR, "mixed-predictors-cv_results_v1.zip")
CODE_DOI <- "10.5281/zenodo.25640832"

# ---- What goes in -----------------------------------------------------------------
# Each entry: destination folder in the deposit, source folder, description.
# For simulation folders the full/ subfolder is used when it exists. Only the
# top-level files of each folder are copied (iters/ checkpoint folders and
# shakedown runs are left out).
SETS <- list(
  list(dest = "01_main_factorial", src = NULL,
       desc = paste("Main factorial (run_simulation.R, July 2026).",
                    "sim_results_v8.csv: iteration-level results;",
                    "sim_summary_v8.csv: condition-level summary.")),
  list(dest = "02_main_factorial_run_files", src = LEGACY_RESULTS_DIR,
       desc = "Run logs and metadata written by run_simulation.R (July 2026), where available."),
  list(dest = "03_gi_validation", src = "gi_validation_v1",
       desc = "Validation simulation of the covariance-penalty identity (gi_validation_v1.R; Section 2.7)."),
  list(dest = "04_gi_results_tables", src = "gi_results_v1_1",
       desc = "Figure 4 and Supplementary Tables S13 and S16 (gi_results_v1_1.R)."),
  list(dest = "05_gi_approximation_table", src = "gi_approx_table_v1",
       desc = "Supplementary Table S12, Proposition 1 against simulated mean G_i (gi_approx_table_v1.R)."),
  list(dest = "06_gi_validation_extension", src = "gi_validation_ext_v1",
       desc = "Extension: rows per subject T = 2, 5, 10 and null signal (gi_validation_ext_v1.R)."),
  list(dest = "07_gi_extension_table", src = "gi_ext_table_v1",
       desc = "Supplementary Table S18 (gi_ext_table_v1.R)."),
  list(dest = "08_pooled_auroc_diagnostic", src = "diag_05_pooled_auroc_sim_v1",
       desc = "Pooled-AUROC diagnostic simulation (diag_05_pooled_auroc_sim_v1.R; Sections 2.3 and 3.7)."),
  list(dest = "09_pooled_auroc_table", src = "diag05_table_v1",
       desc = "Supplementary Table S17 (diag05_table_v1.R).")
)

pick_dir <- function(s) {
  if (is.null(s)) return(NULL)
  d <- if (grepl("^[A-Za-z]:|^/", s)) s else file.path(RESULTS_ROOT, s)
  if (dir.exists(file.path(d, "full"))) d <- file.path(d, "full")
  if (dir.exists(d)) d else NA_character_
}
top_files <- function(d) {
  f <- list.files(d, full.names = TRUE, all.files = FALSE)
  f[!dir.exists(f)]
}

# ---- Build the deposit folder ------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (dir.exists(DEP)) unlink(DEP, recursive = TRUE)
dir.create(DEP)

rows <- list(); notes <- character(0)
for (s in SETS) {
  if (is.null(s$src)) {
    src_files <- file.path(REPO_DIR, c("sim_results_v8.csv", "sim_summary_v8.csv"))
    if (!all(file.exists(src_files))) stop("sim_results_v8.csv or sim_summary_v8.csv not found in REPO_DIR. Nothing was zipped.")
    src_dir <- REPO_DIR
  } else {
    src_dir <- pick_dir(s$src)
    if (is.na(src_dir)) { notes <- c(notes, sprintf("SKIPPED (folder not found): %s", s$src)); next }
    src_files <- top_files(src_dir)
    src_files <- src_files[!grepl("checkpoint|progress|\\.Rhistory$|\\.RData$", basename(src_files), ignore.case = TRUE)]
    if (s$dest == "02_main_factorial_run_files")   # the CSVs are already in 01
      src_files <- src_files[!basename(src_files) %in% c("sim_results_v8.csv", "sim_summary_v8.csv")]
    if (!length(src_files)) { notes <- c(notes, sprintf("SKIPPED (no files): %s", s$src)); next }
  }
  dd <- file.path(DEP, s$dest); dir.create(dd)
  stopifnot(all(file.copy(src_files, dd, copy.date = TRUE)))
  rows[[length(rows) + 1]] <- data.frame(folder = s$dest, file = basename(src_files),
    MB = round(file.size(src_files) / 2^20, 3), source = src_dir,
    md5 = unname(tools::md5sum(src_files)), stringsAsFactors = FALSE)
}
man <- do.call(rbind, rows)
stopifnot(identical(man$md5, unname(tools::md5sum(file.path(DEP, man$folder, man$file)))))

# Privacy guard: nothing from the ROP analyses or patient data file
bad <- grepl("(^|[_ .-])rop|retinop|final daily data", paste(man$folder, man$file), ignore.case = TRUE)
if (any(bad)) stop("Possible ROP-derived file found; nothing was zipped:\n  ",
                   paste(man$folder[bad], man$file[bad], sep = "/", collapse = "\n  "))

write.csv(man[, c("folder", "file", "MB", "md5")], file.path(DEP, "MANIFEST.csv"), row.names = FALSE)

# ---- README for the deposit ---------------------------------------------------------
desc_lines <- unlist(lapply(SETS, function(s) {
  if (!dir.exists(file.path(DEP, s$dest))) return(NULL)
  f <- man$file[man$folder == s$dest]
  c(paste0(s$dest, "/"), paste0("  ", s$desc), paste0("    ", f), "")
}))
readme <- c(
  "Simulation results for:",
  "Hagan JL. Cross-Validated Generalized Leverage and the Optimism of Naive Cross-Validation",
  "for Clinical Prediction Models with Fixed and Repeated-Measures Predictors.",
  "Manuscript submitted to Statistics in Medicine.", "",
  paste0("Code: https://github.com/JosephHaganScD/mixed-predictors-cv, release v2.0.0, DOI ", CODE_DOI, "."),
  "Each folder corresponds to the script named in its description; scripts are in the code release.",
  "run_info.txt and sessionInfo.txt files (where present) record the run settings and R session.",
  "Results of the retinopathy of prematurity empirical illustration are not included because they are",
  "derived from patient data that cannot be shared (institutional review board restrictions).",
  "MANIFEST.csv lists every file with its size and MD5 checksum.", "",
  "Contents", "--------", desc_lines,
  "License: Creative Commons Attribution 4.0 International (CC BY 4.0).",
  "Contact: Joseph L. Hagan, ScD, MSPH, Department of Pediatrics, Section of Neonatology,",
  "Baylor College of Medicine, Houston, Texas.")
writeLines(readme, file.path(DEP, "README.txt"))

# ---- Zip and report -----------------------------------------------------------------
if (file.exists(ZIP)) file.remove(ZIP)
zip::zip(ZIP, files = basename(DEP), recurse = TRUE, root = OUT_DIR)

agg <- aggregate(cbind(files = 1, MB = man$MB) ~ folder, data = man, FUN = sum)
s <- c(sprintf("Deposit folder: %s", DEP),
       sprintf("Files: %d, %.1f MB uncompressed; zip %.1f MB", nrow(man), sum(man$MB), file.size(ZIP) / 2^20),
       "Copies identical to sources (MD5): TRUE", "ROP-derived files: none", "",
       sprintf("  %-30s %4d files %9.1f MB", agg$folder, agg$files, agg$MB), "",
       if (length(notes)) notes else "All folders found.")
writeLines(s, file.path(OUT_DIR, "archive_check.txt"))
cat(s, sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("legacy folder:", LEGACY_RESULTS_DIR, if (dir.exists(LEGACY_RESULTS_DIR)) "" else "(not found)"),
             paste("files:", nrow(man)), "manuscript: SiM (mixed predictors)"),
           file.path(OUT_DIR, "run_info.txt"))
cat("\nUpload this file to Zenodo:", ZIP, "\n")
