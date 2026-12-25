###############################################################################
# gi_results_v1_1.R  Tables, figure and summary for the G_i validation
# simulation. Mixed predictors manuscript (Statistics in Medicine).
# NOT for the DPR paper. Repo: mixed-predictors-cv, scripts/.
#
# Input : <RESULTS_ROOT>/gi_validation_v1/full/gi_val_iterations.csv
#         (written by scripts/gi_validation_v1.R, RUN_MODE "full", 2026-12-08)
# Output: <RESULTS_ROOT>/gi_results_v1/
#   table_gi_main.csv / .docx     identity and decomposition, by condition x learner
#   table_gi_supp.csv / .docx     external bridge, AUROC, matching rate
#   figure_gi.tiff (600 dpi) and figure_gi.pdf   two-panel figure
#   gi_results_summary.txt        pooled statistics quoted in the text
#   run_info.txt, gi_results_sessionInfo.txt
# Quantities (per condition x learner, means over 100 iterations, Monte Carlo
#   standard errors = SD / sqrt(iterations)):
#   O_same   same-predictor Brier optimism of naive CV
#   C        covariance penalty (2/n) sum p(1-p) G_i (Efron 2004 Steinian)
#   Delta    Brier(subject-level CV) - Brier(naive CV), observed partitioning gap
#   EED      T_N - T_S, estimation-error difference (naive minus subject-level)
#   ratio    C / Delta, MCSE by the delta method (paired iterations)
# Word tables need flextable and officer; if absent, CSVs are still written.
# Figure uses base R graphics (no extra packages).
#
# Author: Joseph L. Hagan, ScD, MSPH
# Version: 1.1 (2026-12-08). Changes from v1: panel B now plots C - Delta
#   against EED (the decomposition, identity line), which shows the learner
#   contrast; y-axis labels moved clear of tick labels; the O_same - C column
#   moved from the main to the supplementary table; table font 7 pt.
###############################################################################

# =============================================================================
# PATHS (from config_local.R)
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
stopifnot(exists("REPO_DIR"))
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
SCRIPT_NAME <- "gi_results_v1_1"
IN_FILE <- file.path(RESULTS_ROOT, "gi_validation_v1", "full", "gi_val_iterations.csv")
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(IN_FILE))

d <- read.csv(IN_FILE, stringsAsFactors = FALSE)
d$EED <- d$est_err_diff
d$learner_lab <- ifelse(d$learner == "ridge_linear", "Penalized LR", "XGBoost")
d$set_lab <- c(fixed_only = "Fixed only", longitudinal_only = "Longitudinal only",
               mixed = "Mixed")[d$predictor_set]

mcse <- function(x) sd(x) / sqrt(length(x))
ratio_mcse <- function(a, b) {               # MCSE of mean(a)/mean(b), paired
  m <- length(a); ma <- mean(a); mb <- mean(b); r <- ma / mb
  sqrt((var(a) + r^2 * var(b) - 2 * r * cov(a, b)) / m) / abs(mb)
}

key <- c("cond_id", "learner")
g <- split(d, d[, key], drop = TRUE)
S <- do.call(rbind, lapply(g, function(x) data.frame(
  cond_id = x$cond_id[1], arm = x$arm[1], set = x$set_lab[1], ICC = x$ICC[1],
  rho = x$rho[1], n = x$n[1], R2 = x$R2_total[1], learner = x$learner_lab[1],
  iters = nrow(x),
  O_same = mean(x$O_same_naive), O_same_se = mcse(x$O_same_naive),
  C = mean(x$C_hat), C_se = mcse(x$C_hat),
  diff = mean(x$O_same_naive - x$C_hat), diff_se = mcse(x$O_same_naive - x$C_hat),
  O_subj = mean(x$O_same_subj), O_subj_se = mcse(x$O_same_subj),
  Delta = mean(x$Delta), Delta_se = mcse(x$Delta),
  EED = mean(x$EED), EED_se = mcse(x$EED),
  ratio = mean(x$C_hat) / mean(x$Delta), ratio_se = ratio_mcse(x$C_hat, x$Delta),
  ext_opt = mean(x$ext_opt_naive), ext_rem = mean(x$ext_remainder),
  auc_naive = mean(x$auc_naive), auc_subj = mean(x$auc_subj), auc_ext = mean(x$auc_ext),
  auc_opt = mean(x$auc_opt_naive), auc_opt_subj = mean(x$auc_opt_subj),
  nn = mean(x$nn_match_rate), mean_G = mean(x$mean_G),
  stringsAsFactors = FALSE)))
S <- S[order(S$arm != "main", S$n, S$R2, match(S$set, c("Fixed only", "Longitudinal only", "Mixed")),
             S$ICC, S$learner), ]
rownames(S) <- NULL

f4 <- function(x) formatC(x, format = "f", digits = 4)
f3 <- function(x) formatC(x, format = "f", digits = 3)
f2 <- function(x) formatC(x, format = "f", digits = 2)
pm <- function(x, se, f = f4) paste0(f(x), " (", f(se), ")")
icc_txt <- ifelse(S$set == "Fixed only", "–", formatC(S$ICC, format = "f", digits = 1))
rho_txt <- ifelse(S$set == "Fixed only", "–", formatC(S$rho, format = "f", digits = 1))

T1 <- data.frame(
  "Predictors" = S$set, "ICC" = icc_txt, "ρ" = rho_txt, "n" = S$n,
  "R²" = f2(S$R2), "Learner" = S$learner,
  "O_same (MCSE)" = pm(S$O_same, S$O_same_se), "C (MCSE)" = pm(S$C, S$C_se),
  "Δ (MCSE)" = pm(S$Delta, S$Delta_se), "EED (MCSE)" = pm(S$EED, S$EED_se),
  "C/Δ (MCSE)" = pm(S$ratio, S$ratio_se, f3),
  check.names = FALSE, stringsAsFactors = FALSE)
T2 <- data.frame(
  "Predictors" = S$set, "ICC" = icc_txt, "ρ" = rho_txt, "n" = S$n,
  "R²" = f2(S$R2), "Learner" = S$learner,
  "O_same \u2212 C (MCSE)" = pm(S$diff, S$diff_se),
  "External Brier optimism" = f4(S$ext_opt), "O_same" = f4(S$O_same),
  "Remainder" = f4(S$ext_rem),
  "AUROC naive" = f3(S$auc_naive), "AUROC subject" = f3(S$auc_subj),
  "AUROC external" = f3(S$auc_ext), "AUROC optimism (naive)" = f3(S$auc_opt),
  "Matching rate" = f3(S$nn), "Mean G_i" = f3(S$mean_G),
  check.names = FALSE, stringsAsFactors = FALSE)
T2$`AUROC naive` <- ifelse(S$auc_naive >= 0.99, paste0(T2$`AUROC naive`, "*"), T2$`AUROC naive`)

write.csv(S,  file.path(OUT_DIR, "gi_results_condition_level.csv"), row.names = FALSE)
write.csv(T1, file.path(OUT_DIR, "table_gi_main.csv"), row.names = FALSE)
write.csv(T2, file.path(OUT_DIR, "table_gi_supp.csv"), row.names = FALSE)

if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  to_docx <- function(tab, file, note) {
    vis <- names(tab)
    tab$key <- paste(S$cond_id)                 # condition key (not displayed)
    ft <- flextable::flextable(tab, col_keys = vis)
    ft <- flextable::merge_v(ft, j = "key", target = c("Predictors", "ICC", "ρ"))
    ft <- flextable::merge_v(ft, j = c("n", "R²"))
    ft <- flextable::theme_booktabs(ft)
    ft <- flextable::fontsize(ft, size = 7, part = "all")
    ft <- flextable::align(ft, j = vis[7:length(vis)], align = "right", part = "all")
    ft <- flextable::valign(ft, valign = "top", part = "body")
    ft <- flextable::add_footer_lines(ft, note)
    ft <- flextable::autofit(ft)
    ft <- flextable::fit_to_width(ft, max_width = 9)
    sect <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))
    flextable::save_as_docx(ft, path = file, pr_section = sect)
  }
  to_docx(T1, file.path(OUT_DIR, "table_gi_main.docx"),
    paste("O_same, same-predictor Brier optimism of naive cross-validation; C, covariance penalty",
          "(2/n)Σp_i(1−p_i)G_i; Δ, subject-level minus naive cross-validated Brier score;",
          "EED, estimation-error difference (naive minus subject-level). Means over 100 iterations;",
          "MCSE, Monte Carlo standard error. Rows with ρ = 0.3 form the sensitivity arm."))
  to_docx(T2, file.path(OUT_DIR, "table_gi_supp.docx"),
    paste("External Brier optimism = O_same + remainder. AUROC by the Mann-Whitney formula.",
          "*Naive AUROC ≥ 0.99 (ceiling). Matching rate: proportion of held-out rows whose",
          "nearest training row (standardized predictors, row-level 10-fold split) belongs to the same subject."))
} else cat("flextable/officer not installed: Word tables skipped (CSVs written).\n")

# ---- Figure (two panels, log-log axes, no titles) ------------------------------
draw_fig <- function() {
  op <- par(mfrow = c(1, 2), mar = c(4.5, 5.5, 1.5, 1), mgp = c(3.6, 0.7, 0), las = 1)
  pch_l <- c("Penalized LR" = 21, "XGBoost" = 24)
  col_s <- c("Fixed only" = "#1b6ca8", "Longitudinal only" = "#e08a00", "Mixed" = "#3a9d5d")
  lim <- range(c(S$O_same, S$C, S$Delta)) * c(0.8, 1.25)
  # A: identity
  plot(S$O_same, S$C, log = "xy", xlim = lim, ylim = lim, type = "n",
       xlab = "Same-predictor Brier optimism, naive CV", ylab = "Covariance penalty, C")
  abline(0, 1, lty = 2, col = "grey40")
  points(S$O_same, S$C, pch = pch_l[S$learner], bg = col_s[S$set], col = "black",
         cex = ifelse(S$n == 200, 1.3, 0.9))
  mtext("A", side = 3, adj = -0.18, line = 0.2, font = 2)
  # B: decomposition, C - Delta vs EED (linear axes)
  dx <- S$EED; dy <- S$C - S$Delta
  lb <- range(c(dx, dy)); lb <- lb + c(-1, 1) * 0.05 * diff(lb)
  plot(dx, dy, xlim = lb, ylim = lb, type = "n",
       xlab = "Estimation-error difference, EED",
       ylab = expression(paste("Penalty minus partitioning gap, ", C - Delta)))
  abline(0, 1, lty = 2, col = "grey40"); abline(h = 0, v = 0, col = "grey85")
  points(dx, dy, pch = pch_l[S$learner], bg = col_s[S$set], col = "black",
         cex = ifelse(S$n == 200, 1.3, 0.9))
  mtext("B", side = 3, adj = -0.18, line = 0.2, font = 2)
  legend("topleft", bty = "n", cex = 0.75,
         legend = c(names(pch_l), names(col_s), "n = 50 (small), 200 (large)"),
         pch = c(pch_l, 22, 22, 22, NA), pt.bg = c("white", "white", col_s, NA))
  par(op)
}
tiff(file.path(OUT_DIR, "figure_gi.tiff"), width = 9, height = 4.5, units = "in",
     res = 600, compression = "lzw"); draw_fig(); dev.off()
pdf(file.path(OUT_DIR, "figure_gi.pdf"), width = 9, height = 4.5); draw_fig(); dev.off()

# ---- Pooled statistics for the text --------------------------------------------
sink(file.path(OUT_DIR, "gi_results_summary.txt"), split = TRUE)
cat("G_i validation results (gi_results_v1.R,", format(Sys.time()), ")\n")
cat(sprintf("Iterations: %d rows; conditions x learners: %d\n", nrow(d), nrow(S)))
cat(sprintf("Zero controls: max |G_i| subject-level CV = %g; max determinism diff = %g\n",
            max(d$G_ctrl_maxabs), max(d$det_diff)))
for (L in unique(d$learner_lab)) {
  x <- d[d$learner_lab == L, ]; dif <- x$O_same_naive - x$C_hat
  cat(sprintf("\n%s\n  pooled O_same - C = %.5f (MCSE %.5f)\n  pooled O_same_subj = %.5f (MCSE %.5f)\n",
              L, mean(dif), mcse(dif), mean(x$O_same_subj), mcse(x$O_same_subj)))
  s <- S[S$learner == L, ]
  cat(sprintf("  conditions with |z| > 2: %d of %d\n", sum(abs(s$diff / s$diff_se) > 2), nrow(s)))
  cat(sprintf("  C/Delta range %.3f to %.3f; EED range %.4f to %.4f\n",
              min(s$ratio), max(s$ratio), min(s$EED), max(s$EED)))
  cat(sprintf("  conditions with C/Delta > 1: %d; all have EED > 0: %s\n",
              sum(s$ratio > 1), all(s$EED[s$ratio > 1] > 0)))
  cat(sprintf("  max |remainder| / external optimism: %.3f\n", max(abs(s$ext_rem / s$ext_opt))))
  cat(sprintf("  correlation across conditions: C vs AUROC optimism %.2f; mean G vs matching rate %.2f\n",
              cor(s$C, s$auc_opt), cor(s$mean_G, s$nn)))
  cat(sprintf("  conditions with naive AUROC >= 0.99: %d\n", sum(s$auc_naive >= 0.99)))
}
cat(sprintf("\nCorrelation of C with Delta + EED across all rows: %.4f\n", cor(S$C, S$Delta + S$EED)))
sink()

writeLines(c(capture.output(sessionInfo())), file.path(OUT_DIR, "gi_results_sessionInfo.txt"))
writeLines(c(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
             paste("input:", IN_FILE), "manuscript: SiM (mixed predictors)"),
           file.path(OUT_DIR, "run_info.txt"))
cat("\nOutputs written to", OUT_DIR, "\n")
