###############################################################################
# gi_ext_table_v1.R  Supplementary table of the validation-simulation extension
# (gi_validation_ext_v1.R, full run).
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: one formatted Word table (Supplementary Table S18): identity check,
#   decomposition ratio, Proposition 1 and the exact intercept-only case, and
#   naive versus external AUROC, for the T sweep and null-signal conditions.
# Inputs : RESULTS_ROOT/gi_validation_ext_v1/full/gi_ext_condsummary.csv
# Outputs (RESULTS_ROOT/gi_ext_table_v1/): table_S18_gi_extension.docx,
#   table_S18_gi_extension.csv, run_info.txt, sessionInfo.txt
# Run: source("scripts/gi_ext_table_v1.R") with the repo open as an RStudio
#   project. Nothing in this file is edited.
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
suppressPackageStartupMessages({ library(flextable); library(officer) })

SCRIPT_NAME <- "gi_ext_table_v1"
IN_FILE <- file.path(RESULTS_ROOT, "gi_validation_ext_v1", "full", "gi_ext_condsummary.csv")
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(IN_FILE))

cs <- read.csv(IN_FILE, stringsAsFactors = FALSE)
cs$set <- ifelse(grepl("^fixed", cs$label), "Fixed-only", "Longitudinal-only")
cs <- cs[order(factor(cs$learner, c("ridge_linear", "xgboost")), cs$set, cs$arm == "null", cs$T), ]
neg <- function(s) gsub("-", "\u2212", s)   # true minus sign
f3 <- function(x) neg(sprintf("%.3f", x))
f4 <- function(x) neg(sprintf("%.4f", x))

tab <- data.frame(
  Learner = ifelse(cs$learner == "ridge_linear", "LR", "XGBoost"),
  Set = cs$set, T = cs$T, R2 = ifelse(cs$arm == "null", "0", "0.15"),
  O = f4(cs$O_same_naive), C = f4(cs$C_hat), z = neg(sprintf("%.2f", cs$diff_z)),
  ratio_CD = sprintf("%.2f", cs$ratio_Chat_Delta),
  G = paste0(sprintf("%.4f", cs$mean_G), " (", sprintf("%.4f", cs$mean_G_mcse), ")"),
  G_pred = sprintf("%.4f", cs$E_G_pred), ratio_G = sprintf("%.2f", cs$ratio_G_pred),
  G_int = paste0(sprintf("%.5f", cs$mean_G_int), " / ", sprintf("%.5f", cs$E_G_int)),
  ext_brier = f3(cs$ext_opt_naive),
  auc_naive = sprintf("%.3f", cs$auc_naive), auc_ext = sprintf("%.3f", cs$auc_ext),
  stringsAsFactors = FALSE)
write.csv(tab, file.path(OUT_DIR, "table_S18_gi_extension.csv"), row.names = FALSE, fileEncoding = "UTF-8")

ft <- flextable(tab)
ft <- set_header_labels(ft, Learner = "Learner", Set = "Predictor set", T = "T", R2 = "R\u00b2",
  O = "O", C = "C", z = "z", ratio_CD = "C/\u0394",
  G = "Mean G (MCSE)", G_pred = "Proposition 1", ratio_G = "Ratio",
  G_int = "Simulated / exact", ext_brier = "External Brier optimism",
  auc_naive = "Naive", auc_ext = "External")
ft <- add_header_row(ft, values = c("", "Identity (Brier)", "Leverage", "Intercept-only", "", "AUROC"),
                     colwidths = c(4, 4, 3, 1, 1, 2))
ft <- merge_v(ft, j = c("Learner", "Set"))
ft <- theme_booktabs(ft)
ft <- font(ft, fontname = "Times New Roman", part = "all")
ft <- fontsize(ft, size = 7, part = "all")
ft <- align(ft, j = 3:15, align = "center", part = "all")
ft <- valign(ft, j = c("Learner", "Set"), valign = "top", part = "body")
ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
ft <- autofit(ft)
ft <- fit_to_width(ft, max_width = 9)

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_size = page_size(orient = "landscape")))
doc <- body_add_flextable(doc, ft)
print(doc, target = file.path(OUT_DIR, "table_S18_gi_extension.docx"))

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("input:", IN_FILE), paste("rows:", nrow(tab)),
             "manuscript: SiM (mixed predictors)"), file.path(OUT_DIR, "run_info.txt"))
cat("Wrote", file.path(OUT_DIR, "table_S18_gi_extension.docx"), "\n")
