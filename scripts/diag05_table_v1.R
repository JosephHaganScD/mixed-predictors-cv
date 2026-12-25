###############################################################################
# diag05_table_v1.R  Supplementary table of the pooled AUROC diagnostic
# (diag_05_pooled_auroc_sim_v1.R, full run).
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: one formatted Word table (Supplementary Table S17) separating the
#   training-size and pooling components of subject-level AUROC pessimism and
#   comparing pooled 10-fold, within-fold, LOCO and leave-pair-out estimates
#   against the external AUROC, with Brier counterparts.
# Inputs : RESULTS_ROOT/diag_05_pooled_auroc_sim_v1/full/diag05_condsummary.csv
# Outputs (RESULTS_ROOT/diag05_table_v1/): table_S17_pooled_auroc.docx,
#   table_S17_pooled_auroc.csv, run_info.txt, sessionInfo.txt
# Run: source("scripts/diag05_table_v1.R") with the repo open as an RStudio
#   project. Nothing in this file is edited.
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
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
suppressPackageStartupMessages({ library(flextable); library(officer) })

SCRIPT_NAME <- "diag05_table_v1"
IN_FILE <- file.path(RESULTS_ROOT, "diag_05_pooled_auroc_sim_v1", "full", "diag05_condsummary.csv")
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(IN_FILE))

cs <- read.csv(IN_FILE, stringsAsFactors = FALSE)
cs <- cs[order(factor(cs$learner, c("ridge_linear", "xgboost")), cs$n, cs$p_F, cs$R2_total), ]
fmt <- function(x) {                       # signed, 3 dp, true minus sign
  s <- sprintf("%+.3f", x); s[abs(x) < 0.0005] <- "0.000"; gsub("-", "\u2212", s)
}

tab <- data.frame(
  Learner = ifelse(cs$learner == "ridge_linear", "LR", "XGBoost"),
  n = cs$n, p_F = cs$p_F, R2 = sprintf("%.2f", cs$R2_total),
  AUROC_ext = sprintf("%.3f", cs$auc_ext),
  Training = fmt(cs$train_size_eff), Pooling = fmt(cs$pool_eff_10f),
  Pooled = fmt(cs$opt_pooled), Within = fmt(cs$opt_within),
  LOCO = fmt(cs$opt_loco), LPO = fmt(cs$opt_lpo),
  Brier_subj = fmt(cs$brier_opt_subj), stringsAsFactors = FALSE)
write.csv(tab, file.path(OUT_DIR, "table_S17_pooled_auroc.csv"), row.names = FALSE, fileEncoding = "UTF-8")

ft <- flextable(tab)
ft <- set_header_labels(ft, Learner = "Learner", n = "n", p_F = "p_F", R2 = "R\u00b2",
  AUROC_ext = "AUROC_ext", Training = "Training size", Pooling = "Pooling",
  Pooled = "Pooled 10-fold", Within = "Within-fold", LOCO = "LOCO", LPO = "LPO",
  Brier_subj = "Brier, subject-level")
ft <- add_header_row(ft, values = c("", "Components", "Optimism relative to AUROC_ext", ""),
                     colwidths = c(5, 2, 4, 1))
ft <- merge_v(ft, j = "Learner")
ft <- theme_booktabs(ft)
ft <- font(ft, fontname = "Times New Roman", part = "all")
ft <- fontsize(ft, size = 7, part = "all")
ft <- align(ft, j = 2:12, align = "center", part = "all")
ft <- valign(ft, j = "Learner", valign = "top", part = "body")
ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
ft <- autofit(ft)
ft <- fit_to_width(ft, max_width = 9)

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_size = page_size(orient = "landscape")))
doc <- body_add_flextable(doc, ft)
print(doc, target = file.path(OUT_DIR, "table_S17_pooled_auroc.docx"))

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("input:", IN_FILE), paste("rows:", nrow(tab)),
             "manuscript: SiM (mixed predictors)"), file.path(OUT_DIR, "run_info.txt"))
cat("Wrote", file.path(OUT_DIR, "table_S17_pooled_auroc.docx"), "\n")
