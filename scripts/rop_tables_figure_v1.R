###############################################################################
# rop_tables_figure_v1.R  Table 4, Supplementary Table S9 (Panels A to C) and
# Figure 4 for the ROP empirical illustration, built directly from the
# corrected v2 results (no hand-typed numbers).
# Mixed predictors manuscript (Statistics in Medicine), Section 3.5.
# Repo: mixed-predictors-cv, scripts/. NOT for the DPR paper.
#
# Supersedes figure4_rop_empirical.R (hard-coded July 2026 values) and the
#   ROP part of supplementary_tables_S1_S10.R for Table S9.
# Panels: Table 4 = Tier 1, any ROP, both learners. S9 Panel A = Tier 1,
#   severe ROP. Panel B = Tier 2 matched set (BWGT + GA; Avg_FiO2 + Avg_SpO2,
#   variant V2), any ROP. Panel C = same set, severe ROP.
# Also writes checks used by manuscript text: whether naive XGBoost AUROC
#   was 1.000 in every replicate (Figure 4 caption), the largest
#   |subject-level minus LOCO| per panel (Section 3.5 and 4.5), the
#   additivity departures, and the primary-to-secondary change in naive
#   optimism (outcome-level reversal).
#
# Inputs : <RESULTS_ROOT>/rop_tier1_analysis_v2/rop_tier1_results.rds
#          <RESULTS_ROOT>/rop_tier2_sensitivity_v2/rop_tier2_results.rds
# Outputs: <RESULTS_ROOT>/rop_tables_figure_v1/
#   rop_tables.docx (Table 4 and S9 A to C), table4.csv, tableS9.csv,
#   figure4_rop.tiff and .pdf, rop_text_checks.txt, run_info.txt,
#   sessionInfo.txt
# Run    : source("scripts/rop_tables_figure_v1.R") from the ALL FILES project.
#          Takes seconds.
# Author : Joseph L. Hagan, ScD, MSPH
# Version: 1 (2026-12-24)
###############################################################################

common <- c("scripts/rop_common_v1.R", "rop_common_v1.R")
source(common[file.exists(common)][1])          # config, write_run_files()
suppressPackageStartupMessages({ library(ggplot2); library(flextable); library(officer) })

SCRIPT_NAME <- "rop_tables_figure_v1"
OUT_DIR <- file.path(RESULTS_ROOT, SCRIPT_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
IN1 <- file.path(RESULTS_ROOT, "rop_tier1_analysis_v2", "rop_tier1_results.rds")
IN2 <- file.path(RESULTS_ROOT, "rop_tier2_sensitivity_v2", "rop_tier2_results.rds")
stopifnot(file.exists(IN1), file.exists(IN2))
t1 <- readRDS(IN1); t2 <- readRDS(IN2)

LRN_LAB <- c(ridge = "LR", xgboost = "XGBoost")
ARM_LAB <- c(A = "Fixed-only", B = "Longitudinal-only", C = "Mixed")

# One row per (learner, arm) from a list(A, B, C) of run_config() results
rows_from <- function(res3, lrn) do.call(rbind, lapply(names(ARM_LAB), function(a) {
  r <- res3[[a]]
  data.frame(learner = LRN_LAB[[lrn]], config = ARM_LAB[[a]],
             naive = r$mean_naive, naive_lo = r$pi_naive[[1]], naive_hi = r$pi_naive[[2]],
             naive_min = min(r$naive_aucs),
             subj = r$mean_subj, subj_lo = r$pi_subj[[1]], subj_hi = r$pi_subj[[2]],
             loco = r$loco_auc, loco_lo = r$loco_ci[1], loco_hi = r$loco_ci[3],
             d_naive = r$mean_naive_opt, d_subj = r$mean_subj_dev)
}))
panel <- function(get3) do.call(rbind, lapply(names(LRN_LAB), function(l) rows_from(get3(l), l)))

tab4 <- panel(function(l) t1[[l]]$any_rop)
pA   <- panel(function(l) t1[[l]]$severe_rop)
pB   <- panel(function(l) t2[[l]]$any_rop$V2)
pC   <- panel(function(l) t2[[l]]$severe_rop$V2)

# -----------------------------------------------------------------------------
# Formatting (3 decimals; signed deltas with a true minus sign)
# -----------------------------------------------------------------------------
f3  <- function(x) sprintf("%.3f", x)
sg3 <- function(x, uminus = TRUE) {
  y <- sprintf("%+.3f", round(x, 3) + 0)
  if (uminus) sub("^-", "\u2212", y) else y          # true minus in Word only
}
fmt <- function(d, uminus = TRUE) data.frame(
  Learner = d$learner, Configuration = d$config,
  `AUROC, naive` = f3(d$naive), `AUROC, subject-level` = f3(d$subj),
  `AUROC, LOCO (95% CI)` = sprintf("%s (%s to %s)", f3(d$loco), f3(d$loco_lo), f3(d$loco_hi)),
  `Delta naive` = sg3(d$d_naive, uminus), `Delta subject-level` = sg3(d$d_subj, uminus),
  check.names = FALSE)

write.csv(fmt(tab4, FALSE), file.path(OUT_DIR, "table4.csv"), row.names = FALSE)
write.csv(rbind(cbind(Panel = "A", fmt(pA, FALSE)), cbind(Panel = "B", fmt(pB, FALSE)),
                cbind(Panel = "C", fmt(pC, FALSE))),
          file.path(OUT_DIR, "tableS9.csv"), row.names = FALSE)

ft_make <- function(d) {
  ft <- flextable(fmt(d))
  ft <- set_header_labels(ft, `Delta naive` = "\u0394 naive",
                          `Delta subject-level` = "\u0394 subject-level")
  ft <- merge_v(ft, j = "Learner")
  ft <- theme_booktabs(ft)                           # minimal gridlines
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 9, part = "all")
  ft <- align(ft, j = 3:7, align = "center", part = "all")
  ft <- valign(ft, j = 1, valign = "top")
  ft <- autofit(ft)
  fit_to_width(ft, max_width = 6.5)                 # portrait letter, 1-inch margins
}
ttl <- function(doc, txt) body_add_par(doc, txt, style = "Normal")
doc <- read_docx()
doc <- ttl(doc, paste0("Table 4. Empirical illustration, primary outcome (any retinopathy of ",
  "prematurity). Values from rop_tier1_analysis_v2; caption text unchanged from the manuscript."))
doc <- body_add_flextable(doc, ft_make(tab4))
doc <- body_add_par(doc, "")
doc <- ttl(doc, "Supplementary Table S9, Panel A. Secondary outcome (severe ROP), full predictor set.")
doc <- body_add_flextable(doc, ft_make(pA))
doc <- body_add_par(doc, "")
doc <- ttl(doc, paste0("Panel B. Reduced set matched to simulation conditions (BWGT, GA; ",
                       "Avg_FiO2, Avg_SpO2). Primary outcome."))
doc <- body_add_flextable(doc, ft_make(pB))
doc <- body_add_par(doc, "")
doc <- ttl(doc, "Panel C. Reduced set as in Panel B. Secondary outcome.")
doc <- body_add_flextable(doc, ft_make(pC))
print(doc, target = file.path(OUT_DIR, "rop_tables.docx"))

# -----------------------------------------------------------------------------
# Figure 4 (design unchanged from figure4_rop_empirical.R)
# -----------------------------------------------------------------------------
STRAT <- c("Naive 10-fold", "Subject 10-fold", "LOCO")
fd <- rbind(
  data.frame(learner = tab4$learner, config = tab4$config, strategy = STRAT[1],
             auroc = tab4$naive, lo = tab4$naive_lo, hi = tab4$naive_hi),
  data.frame(learner = tab4$learner, config = tab4$config, strategy = STRAT[2],
             auroc = tab4$subj, lo = tab4$subj_lo, hi = tab4$subj_hi),
  data.frame(learner = tab4$learner, config = tab4$config, strategy = STRAT[3],
             auroc = tab4$loco, lo = tab4$loco_lo, hi = tab4$loco_hi))
fd$learner  <- factor(fd$learner, levels = unname(LRN_LAB))
fd$config   <- factor(fd$config, levels = unname(ARM_LAB))
fd$strategy <- factor(fd$strategy, levels = STRAT)
ylo <- min(0.40, floor(min(fd$lo) * 10) / 10)

fig4 <- ggplot(fd, aes(config, auroc, shape = strategy, group = strategy)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.45),
                width = 0.12, linewidth = 0.45, color = "grey40") +
  geom_point(aes(size = strategy), position = position_dodge(width = 0.45),
             color = "black", fill = "black") +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey60", linewidth = 0.4) +
  facet_wrap(~ learner, nrow = 1) +
  scale_shape_manual(values = c(16, 1, 18), name = "CV strategy") +
  scale_size_manual(values = c(2.5, 2.5, 3.0), name = "CV strategy") +
  scale_y_continuous(limits = c(ylo, 1.02), breaks = seq(0.4, 1.0, by = 0.1),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Predictor configuration", y = "AUROC") +       # no title (Joe's convention)
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(face = "bold", size = 9),
        axis.text.x = element_text(angle = 20, hjust = 1, size = 8.5),
        axis.title = element_text(size = 9), legend.position = "bottom",
        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "lines"))
ggsave(file.path(OUT_DIR, "figure4_rop.tiff"), fig4, width = 17.4, height = 10,
       units = "cm", dpi = 300, compression = "lzw")
ggsave(file.path(OUT_DIR, "figure4_rop.pdf"), fig4, width = 17.4, height = 10, units = "cm")

# -----------------------------------------------------------------------------
# Checks for statements in the text
# -----------------------------------------------------------------------------
chk <- file.path(OUT_DIR, "rop_text_checks.txt")
sink(chk, split = TRUE)
tryCatch({
  cat("ROP text checks (rop_tables_figure_v1)\n", format(Sys.time()), "\n\n")
  x <- tab4[tab4$learner == "XGBoost" & tab4$config != "Longitudinal-only", ]
  cat("Figure 4 caption: minimum naive XGBoost AUROC over the 50 replicates (primary, full set)\n")
  for (i in seq_len(nrow(x)))
    cat(sprintf("  %-18s min = %.4f  (1.000 in every replicate: %s)\n", x$config[i],
                x$naive_min[i], x$naive_min[i] >= 0.9995))
  cat("\nLargest |subject-level minus LOCO| by panel (and where)\n")
  for (nm in c("Table 4", "S9 A", "S9 B", "S9 C")) {
    d <- list(`Table 4` = tab4, `S9 A` = pA, `S9 B` = pB, `S9 C` = pC)[[nm]]
    k <- which.max(abs(d$d_subj))
    cat(sprintf("  %-8s %.3f  (%s, %s)\n", nm, abs(d$d_subj[k]), d$learner[k], d$config[k]))
  }
  cat("\nAdditivity: naive optimism, mixed minus (fixed + longitudinal); negative = sub-additive\n")
  for (nm in c("Table 4", "S9 A", "S9 B", "S9 C")) {
    d <- list(`Table 4` = tab4, `S9 A` = pA, `S9 B` = pB, `S9 C` = pC)[[nm]]
    for (l in unname(LRN_LAB)) {
      e <- d[d$learner == l, ]; dn <- setNames(e$d_naive, e$config)
      cat(sprintf("  %-8s %-8s %+.4f\n", nm, l,
                  dn[["Mixed"]] - dn[["Fixed-only"]] - dn[["Longitudinal-only"]]))
    }
  }
  cat("\nOutcome-level reversal: naive optimism, primary -> secondary\n")
  rv <- function(p, s, lab) for (i in seq_len(nrow(p)))
    cat(sprintf("  %-12s %-8s %-18s %+.3f -> %+.3f  (%s)\n", lab, p$learner[i], p$config[i],
                p$d_naive[i], s$d_naive[i], ifelse(s$d_naive[i] < p$d_naive[i], "falls", "rises")))
  rv(tab4, pA, "Full set"); rv(pB, pC, "Reduced set")
  cat("\nLOCO AUROC, primary -> secondary (XGBoost)\n")
  for (pr in list(list(tab4, pA, "Full set"), list(pB, pC, "Reduced set"))) {
    p <- pr[[1]]; s <- pr[[2]]; i <- which(p$learner == "XGBoost")
    cat(sprintf("  %-12s %-18s %.3f -> %.3f\n", pr[[3]], p$config[i], p$loco[i], s$loco[i]), sep = "")
  }
  cat("\nTable 4 (as written to table4.csv)\n"); print(fmt(tab4, FALSE), row.names = FALSE)
}, finally = sink())

write_run_files(OUT_DIR, SCRIPT_NAME, c(paste("input:", IN1), paste("input:", IN2)))
cat(sprintf("\nOutputs in: %s\n", OUT_DIR))
