###############################################################################
# gi_approx_table_v1.R  Table X: linear-learner approximation to E(G_i)
# (Appendix A.7) against the simulated mean G_i, by validation condition.
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Approximation (A.7): E(G_i) ~ [(T - 1)/(nT - 1)] (1 + sum_d rbar_d), with
#   rbar_d = 1 for a fixed predictor and ICC + (1 - ICC) rhobar_T for a
#   longitudinal predictor, rhobar_T = [2/(T(T - 1))] sum_{l=1}^{T-1} (T - l) rho^l.
#   Compared with the penalized LR mean G_i (the learner the approximation is
#   for). XGBoost mean G_i is shown alongside for contrast (no approximation).
# Design constants from gi_validation_v1.R: T = 30 (read from the run's
#   gi_val_sessionInfo.txt when present), p_F = 5 and p_L = 5 (0 when absent).
#
# Input : <RESULTS_ROOT>/gi_validation_v1/full/gi_val_iterations.csv
#         (and gi_val_sessionInfo.txt in the same folder, for T)
# Outputs: <RESULTS_ROOT>/gi_approx_table_v1/
#   table_gi_approx.csv, table_gi_approx.docx, gi_approx_summary.txt,
#   run_info.txt, sessionInfo.txt
# Run    : source("scripts/gi_approx_table_v1.R") from the ALL FILES project.
#          Takes seconds.
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-24)
###############################################################################

find_config <- function() {
  for (d in unique(c(getwd(), tryCatch(dirname(rstudioapi::getSourceEditorContext()$path),
                                        error = function(e) NULL)))) {
    d <- normalizePath(d, winslash = "/", mustWork = FALSE)
    for (k in 1:4) {
      f <- file.path(d, "config_local.R"); if (file.exists(f)) return(f); d <- dirname(d)
    }
  }
  stop("config_local.R not found. Open the ALL FILES project first.")
}
source(find_config())
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")

SCRIPT_NAME <- "gi_approx_table_v1"
IN_DIR  <- file.path(RESULTS_ROOT, "gi_validation_v1", "full")
IN_FILE <- file.path(IN_DIR, "gi_val_iterations.csv")
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
stopifnot(file.exists(IN_FILE))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# T from the run record if available (guards against a silent design change)
T_OBS <- 30L
si <- file.path(IN_DIR, "gi_val_sessionInfo.txt")
if (file.exists(si)) {
  m <- regmatches(readLines(si), regexpr("T=[0-9]+", readLines(si)))
  if (length(m)) T_OBS <- as.integer(sub("T=", "", m[1]))
} else warning("gi_val_sessionInfo.txt not found; using T = 30 from gi_validation_v1.R")
P_EACH <- 5L

d <- read.csv(IN_FILE, stringsAsFactors = FALSE)
stopifnot(all(c("cond_id", "predictor_set", "ICC", "rho", "n", "R2_total",
                "learner", "mean_G", "arm") %in% names(d)))

rhobar <- function(rho, T) { l <- seq_len(T - 1); sum((T - l) * rho^l) * 2 / (T * (T - 1)) }
rbar_long <- function(icc, rho, T) icc + (1 - icc) * rhobar(rho, T)

# Condition-level simulated mean G_i and MCSE, by learner
agg <- function(lrn) {
  x <- d[d$learner == lrn, ]
  s <- split(x$mean_G, x$cond_id)
  data.frame(cond_id = as.integer(names(s)), G = vapply(s, mean, 0),
             mcse = vapply(s, function(v) sd(v) / sqrt(length(v)), 0),
             iters = vapply(s, length, 0L))
}
lin <- agg("ridge_linear"); xgb <- agg("xgboost")
cond <- unique(d[, c("cond_id", "arm", "predictor_set", "ICC", "rho", "n", "R2_total")])
cond <- cond[order(cond$cond_id), ]

p_F <- ifelse(cond$predictor_set == "longitudinal_only", 0L, P_EACH)
p_L <- ifelse(cond$predictor_set == "fixed_only", 0L, P_EACH)
rb  <- ifelse(p_L > 0, mapply(rbar_long, cond$ICC, cond$rho, MoreArgs = list(T = T_OBS)), NA)
approx <- (T_OBS - 1) / (cond$n * T_OBS - 1) * (1 + p_F + p_L * ifelse(is.na(rb), 0, rb))

tab <- data.frame(cond, p_F = p_F, p_L = p_L, rbar_long = rb, approx = approx,
                  G_lin = lin$G[match(cond$cond_id, lin$cond_id)],
                  mcse_lin = lin$mcse[match(cond$cond_id, lin$cond_id)],
                  G_xgb = xgb$G[match(cond$cond_id, xgb$cond_id)])
tab$ratio <- tab$approx / tab$G_lin
tab$xgb_over_lin <- tab$G_xgb / tab$G_lin
write.csv(tab, file.path(OUT_DIR, "table_gi_approx.csv"), row.names = FALSE)

# Summary quoted in Appendix A.7 and Results
sink(file.path(OUT_DIR, "gi_approx_summary.txt"), split = TRUE)
tryCatch({
  cat("A.7 approximation vs simulated mean G_i (penalized LR)\n", format(Sys.time()), "\n")
  cat(sprintf("T = %d; conditions = %d; iterations per condition = %d to %d\n\n", T_OBS,
              nrow(tab), min(lin$iters), max(lin$iters)))
  cat(sprintf("Ratio approx/simulated: min %.3f, median %.3f, max %.3f\n",
              min(tab$ratio), median(tab$ratio), max(tab$ratio)))
  cat(sprintf("Largest |ratio - 1|: %.3f (%s)\n", max(abs(tab$ratio - 1)),
              tab$predictor_set[which.max(abs(tab$ratio - 1))]))
  z <- (tab$approx - tab$G_lin) / tab$mcse_lin
  cat(sprintf("|approx - simulated| / MCSE: median %.1f, max %.1f\n", median(abs(z)), max(abs(z))))
  cat("\nRatio by predictor set (min / median / max)\n")
  for (s in unique(tab$predictor_set)) {
    r <- tab$ratio[tab$predictor_set == s]
    cat(sprintf("  %-18s %.3f / %.3f / %.3f\n", s, min(r), median(r), max(r)))
  }
  cat(sprintf("\nXGBoost mean G_i / LR mean G_i: min %.1f, median %.1f, max %.1f\n",
              min(tab$xgb_over_lin), median(tab$xgb_over_lin), max(tab$xgb_over_lin)))
}, finally = sink())

# Word table (portrait letter, 1-inch margins; minimal gridlines)
if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  library(flextable); library(officer)
  setlab <- c(fixed_only = "Fixed-only", longitudinal_only = "Longitudinal-only", mixed = "Mixed")
  dash <- "\u2013"
  out <- data.frame(
    set = setlab[tab$predictor_set], n = tab$n, R2 = sprintf("%.2f", tab$R2_total),
    ICC = ifelse(tab$p_L > 0, sprintf("%.1f", tab$ICC), dash),
    rho = ifelse(tab$p_L > 0, sprintf("%.1f", tab$rho), dash),
    rbar = ifelse(is.na(tab$rbar_long), dash, sprintf("%.3f", tab$rbar_long)),
    approx = sprintf("%.4f", tab$approx),
    sim = sprintf("%.4f (%.5f)", tab$G_lin, tab$mcse_lin),
    ratio = sprintf("%.2f", tab$ratio), xgb = sprintf("%.3f", tab$G_xgb))
  hdr <- list(set = "Predictor set", n = "n", R2 = "R\u00b2", ICC = "ICC", rho = "\u03c1",
              rbar = "r\u0304 (longitudinal)", approx = "Approximate E(G)",
              sim = "Simulated mean G (MCSE)", ratio = "Ratio", xgb = "XGBoost mean G")
  ord <- order(tab$arm != "main", tab$predictor_set, tab$n, tab$R2_total, tab$ICC)
  ft <- flextable(out[ord, ])
  ft <- do.call(set_header_labels, c(list(x = ft), hdr))  # Unicode labels, ASCII keys
  ft <- theme_booktabs(ft)
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 8, part = "all")
  ft <- align(ft, j = 2:10, align = "center", part = "all")
  ft <- hline(ft, i = sum(tab$arm == "main"),
              border = officer::fp_border(width = 0.75))   # main | rho = 0.3 arm
  ft <- autofit(ft); ft <- fit_to_width(ft, max_width = 6.5)
  doc <- read_docx()
  doc <- body_add_par(doc, paste0("Table X (draft). Linear-learner approximation to the expected ",
    "cross-validated generalized leverage (Appendix A.7) against the simulated mean G_i under ",
    "penalized logistic regression; gradient boosted tree mean G_i shown for contrast. Rows below ",
    "the rule: sensitivity conditions with \u03c1 = 0.3. T = ", T_OBS, "."))
  doc <- body_add_flextable(doc, ft)
  print(doc, target = file.path(OUT_DIR, "table_gi_approx.docx"))
} else message("flextable/officer not installed: CSV written, Word table skipped")

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("input:", IN_FILE), paste("T:", T_OBS), "manuscript: SiM (mixed predictors)"),
           file.path(OUT_DIR, "run_info.txt"))
cat(sprintf("\nOutputs in: %s\n", OUT_DIR))
