###############################################################################
# fig_prop1_v1.R  Figure 5: accuracy of Proposition 1 (Appendix A.7).
# Mixed predictors manuscript (Statistics in Medicine). NOT for the DPR paper.
# Repo: mixed-predictors-cv, scripts/.
#
# Purpose: (A) plot the Proposition 1 approximation to E(G_i) against the simulated
#   mean G_i under penalized logistic regression, for the 28 validation
#   conditions (T = 30) and the 8 extension conditions (T = 2, 5, 10 at
#   R2 = 0.15; null signal at T = 30), with the identity line; (B) the ratio of
#   approximation to simulated mean by T. No simulation;
#   reads existing outputs only.
# Inputs : RESULTS_ROOT/gi_approx_table_v1/table_gi_approx.csv
#          RESULTS_ROOT/gi_validation_ext_v1/full/gi_ext_condsummary.csv
# Outputs (RESULTS_ROOT/fig_prop1_v1/): Figure5_prop1.tiff (600 dpi, LZW),
#   Figure5_prop1.png (300 dpi), Figure5_prop1.pdf, figure5_data.csv,
#   run_info.txt, sessionInfo.txt
# Run: source("scripts/fig_prop1_v1.R") with the repo open as an RStudio
#   project. Nothing in this file is edited. Takes seconds.
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-26)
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
library(ggplot2)

SCRIPT_NAME <- "fig_prop1_v1"
IN_MAIN <- file.path(RESULTS_ROOT, "gi_approx_table_v1", "table_gi_approx.csv")
IN_EXT  <- file.path(RESULTS_ROOT, "gi_validation_ext_v1", "full", "gi_ext_condsummary.csv")
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
stopifnot(file.exists(IN_MAIN), file.exists(IN_EXT))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

set_lab <- function(s) c(fixed_only = "Fixed-only", longitudinal_only = "Longitudinal-only",
                         mixed = "Mixed")[s]

# ---- Data ---------------------------------------------------------------------------
m <- read.csv(IN_MAIN, stringsAsFactors = FALSE)
main <- data.frame(set = set_lab(m$predictor_set), approx = m$approx, sim = m$G_lin,
                   T = 30L, design = "Validation simulation (T = 30)", lab = "",
                   stringsAsFactors = FALSE)

e <- read.csv(IN_EXT, stringsAsFactors = FALSE)
e <- e[e$learner == "ridge_linear", ]
ext <- data.frame(set = ifelse(grepl("^fixed", e$label), "Fixed-only", "Longitudinal-only"),
                  approx = e$E_G_pred, sim = e$mean_G, T = e$T,
                  design = "Extension (T = 2, 5, 10; null signal at T = 30)",
                  lab = ifelse(e$arm == "null", "T = 30, null", paste0("T = ", e$T)),
                  stringsAsFactors = FALSE)
stopifnot(nrow(main) == 28, nrow(ext) == 8)
dat <- rbind(main, ext)
dat$ratio <- dat$approx / dat$sim
write.csv(dat, file.path(OUT_DIR, "figure5_data.csv"), row.names = FALSE)

# ---- Figure: (A) approximation vs simulated mean; (B) ratio by T --------------------
library(patchwork)
lims <- range(c(dat$approx, dat$sim)) * c(0.85, 1.15)
brks <- c(0.01, 0.02, 0.05, 0.1, 0.2)
shp <- scale_shape_manual(values = c("Fixed-only" = 21, "Longitudinal-only" = 24, "Mixed" = 22),
                          name = "Predictor set")
fil <- scale_fill_manual(values = c("Validation simulation (T = 30)" = "grey25",
                                    "Extension (T = 2, 5, 10; null signal at T = 30)" = "white"),
                         name = NULL)
pA <- ggplot(dat, aes(approx, sim)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(aes(shape = set, fill = design), size = 2.2, stroke = 0.5, colour = "black") +
  scale_x_log10(limits = lims, breaks = brks) + scale_y_log10(limits = lims, breaks = brks) +
  shp + fil + coord_equal() +
  labs(x = expression("Proposition 1 approximation to E(" * G[i] * ")"),
       y = expression("Simulated mean " * G[i]), tag = "A")
set.seed(1)
dat$T_plot <- dat$T * exp(ifelse(dat$set == "Fixed-only", -0.06,
                                 ifelse(dat$set == "Mixed", 0.06, 0)))   # small horizontal offset
pB <- ggplot(dat, aes(T_plot, ratio)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
  geom_point(aes(shape = set, fill = design), size = 2.2, stroke = 0.5, colour = "black") +
  scale_x_log10(breaks = c(2, 5, 10, 30)) +
  scale_y_continuous(limits = c(0.88, 1.06), breaks = seq(0.90, 1.05, 0.05)) +
  shp + fil +
  labs(x = "Observations per subject (T)", y = "Approximation / simulated mean", tag = "B")
p <- (pA + pB) + plot_layout(guides = "collect", widths = c(1, 1)) &
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.6), order = 2, ncol = 1),
         shape = guide_legend(override.aes = list(fill = "grey60"), order = 1, ncol = 1)) &
  theme_bw(base_size = 10) &
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.box = "horizontal", legend.key.size = unit(0.42, "cm"))

ggsave(file.path(OUT_DIR, "Figure5_prop1.tiff"), p, width = 7, height = 4.4, units = "in",
       dpi = 600, compression = "lzw")
ggsave(file.path(OUT_DIR, "Figure5_prop1.png"), p, width = 7, height = 4.4, units = "in", dpi = 300)
ggsave(file.path(OUT_DIR, "Figure5_prop1.pdf"), p, width = 7, height = 4.4, units = "in")

# ---- Summary ------------------------------------------------------------------------
s <- c(sprintf("Points: %d (28 validation, 8 extension)", nrow(dat)),
       sprintf("Ratio approx/simulated, validation: %.2f to %.2f (median %.2f)",
               min(dat$ratio[1:28]), max(dat$ratio[1:28]), median(dat$ratio[1:28])),
       sprintf("Ratio approx/simulated, extension T = %s: %s", ext$T,
               sprintf("%.3f (%s)", dat$ratio[29:36], ext$set)))
writeLines(s, file.path(OUT_DIR, "run_info.txt"))
cat(s, sep = "\n")
cat(paste("script:", SCRIPT_NAME), paste("run date:", Sys.time()),
    "manuscript: SiM (mixed predictors)", file = file.path(OUT_DIR, "run_info.txt"),
    sep = "\n", append = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFigure written to", OUT_DIR, "\n")
