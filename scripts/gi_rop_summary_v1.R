###############################################################################
# gi_rop_summary_v1.R  Summary of the ROP G_i illustration with alternative
# plug-in probabilities. Mixed predictors manuscript (Statistics in Medicine).
# Repo: mixed-predictors-cv, scripts/. NOT for the DPR paper.
#
# Input : <RESULTS_ROOT>/gi_rop_v1/gi_rop_subject_G.csv (from gi_rop_v1.R)
# Output: <RESULTS_ROOT>/gi_rop_summary_v1/gi_rop_plugin_table.csv, run_info.txt
# Penalty C = (2/n) sum p_hat(1 - p_hat) G_i, averaged over fold repeats, with
#   three plug-in choices for p_hat:
#   own   : the learner's own subject-level CV predictions (as in gi_rop_v1.R)
#   common: penalized LR subject-level CV predictions, mixed V1 set, for both
#           learners (a smooth leak-free model; Efron 2004, Remark A)
#   loco  : the learner's own LOCO predictions
#   Delta = Brier(subject-level CV) - Brier(naive CV). Ratios C/Delta.
# Author: Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-08)
###############################################################################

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
if (!exists("RESULTS_ROOT")) RESULTS_ROOT <- file.path(REPO_DIR, "results")
IN  <- file.path(RESULTS_ROOT, "gi_rop_v1", "gi_rop_subject_G.csv")
OUT <- file.path(RESULTS_ROOT, "gi_rop_summary_v1")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(IN, stringsAsFactors = FALSE)

ref <- d[d$learner == "ridge" & d$set == "mixed_V1" & d$rep == 1, c("Case_ID", "p_subjcv")]
d$p_common <- ref$p_subjcv[match(d$Case_ID, ref$Case_ID)]
pen <- function(p, G) 2 * mean(p * (1 - p) * G)

per <- do.call(rbind, lapply(split(d, list(d$set, d$learner, d$rep), drop = TRUE), function(x)
  data.frame(set = x$set[1], learner = x$learner[1], rep = x$rep[1],
             C_own = pen(x$p_subjcv, x$G), C_common = pen(x$p_common, x$G),
             C_loco = pen(x$p_loco, x$G),
             Delta = mean((x$yhat_subj - x$y)^2) - mean((x$yhat_naive - x$y)^2),
             mean_G = mean(x$G))))
tab <- do.call(rbind, lapply(split(per, list(per$set, per$learner), drop = TRUE), function(x) {
  m <- colMeans(x[, c("C_own", "C_common", "C_loco", "Delta", "mean_G")])
  data.frame(set = x$set[1], learner = x$learner[1], reps = nrow(x), t(m),
             ratio_own = m["C_own"] / m["Delta"], ratio_common = m["C_common"] / m["Delta"],
             ratio_loco = m["C_loco"] / m["Delta"], row.names = NULL)
}))
ord <- c("fixed", "long_V1", "long_V2", "mixed_V1", "mixed_V2")
tab <- tab[order(tab$learner, match(tab$set, ord)), ]
write.csv(tab, file.path(OUT, "gi_rop_plugin_table.csv"), row.names = FALSE)
writeLines(c("script: gi_rop_summary_v1", paste("run date:", Sys.time()), paste("input:", IN),
             "manuscript: SiM (mixed predictors)"), file.path(OUT, "run_info.txt"))
op <- options(width = 160); print(format(tab, digits = 3), row.names = FALSE); options(op)
cat("\nOutputs written to", OUT, "\n")
