# mixed-predictors-cv

Code for: Hagan JL. *Cross-Validated Generalized Leverage and the Optimism of Naive Cross-Validation for Clinical Prediction Models with Fixed and Repeated-Measures Predictors.* Manuscript submitted to *Statistics in Medicine*.

The code reproduces the Monte Carlo simulation (567 conditions; penalized logistic regression and gradient boosted trees; naive versus subject-level 10-fold cross-validation), the supplementary analyses, the validation of the covariance-penalty identity for cross-validated generalized leverage, the pooled-AUROC diagnostic, and the empirical illustration in a retinopathy of prematurity cohort.

Release v2.1.0 is the version used for the submitted manuscript. (Release v2.0.0 lacked the Figure 5 script; release v1.0.0, September 2026, accompanied an earlier version of the manuscript.)

## Setup

1. Install R (4.6.1 was used) and the packages listed in `check_packages.R` (main packages: glmnet 5.0, xgboost 3.2.1.1, pROC 1.19.0.1, future, furrr, flextable, officer, ggplot2).
2. Copy `config_local_TEMPLATE.R` to `config_local.R` in the repository root and set `REPO_DIR` (this folder), and optionally `RESULTS_ROOT` (where results are written; default `results/`) and `ROP_DATA_FILE`. `config_local.R` is ignored by git.
3. Open the folder as an RStudio project and run scripts with `source("scripts/<name>.R")`. Scripts in `scripts/` are never edited to run them; each writes to `RESULTS_ROOT/<script name>/` together with `run_info.txt` and `sessionInfo.txt`.

Long simulations run a short shakedown by default. A full run is requested by adding `RUN_MODE <- "full"` to `config_local.R` (remove it afterwards).

## Repository layout

**Shared simulation code (root).** `dgm.R` (data-generating model), `learners.R` (penalized logistic regression and gradient boosted trees, hyperparameter rules), `cv_strategies.R` (naive and subject-level fold assignment), `metrics.R` (AUROC, Brier score, uniqueness statistics), `simulate.R` (one iteration), `io_retry.R` (robust file writing).

**Main factorial and supplementary analyses (July to October 2026, root).** These scripts were run in July to October 2026 and are included as run. `run_simulation.R` and `run_supplemental.R` set their working directory and output location with `setwd()` and path variables near the top of each file, and the `7-19-26_*` scripts set an output folder near the top; edit those lines to run them on another machine.

| Script | Manuscript output |
|---|---|
| `run_simulation.R` | Main factorial (Arms A to C); condition-level summary `sim_summary_v8.csv` |
| `run_supplemental.R` | Combined supplemental analysis (described in the script header) |
| `7-19-26_categorical_fixed_arm_3.R` | Fixed-predictor composition factorial (`categorical_results.csv`) |
| `7-19-26_penalty_sensitivity_4.R` | Penalty sensitivity analysis (`penalty_results.csv`; Supplementary Table S7) |
| `7-19-26_fingerprint_stability.R` | Fingerprint stability diagnostic (`fingerprint_stability_summary.csv`; Supplementary Table S5) |
| `7-19-26_mixed_fingerprint_stability.R` | Mixed-fingerprint stability (`mixed_fingerprint_stability.csv`; Supplementary Table S8) |
| `supplementary_tables_S1_S10.R` | Supplementary Tables S1 to S8 and S10 (S9 is now produced by `scripts/rop_tables_figure_v1.R`) |
| `9-10-26_simmm_results_graphs_revised.R` | Figures 1 to 3 |
| `r2_robustness_check.R` | Signal-strength robustness check cited in Section 3 |
| `s11_between_iteration_intervals.R` | Supplementary Table S11 |

**Generalized leverage, pooled AUROC diagnostic, and empirical illustration (December 2026, `scripts/`).**

| Script | Manuscript output |
|---|---|
| `gi_validation_v1.R` | Validation simulation of the covariance-penalty identity (Section 2.7) |
| `gi_results_v1_1.R` | Figure 4; Supplementary Tables S13 and S16 |
| `gi_approx_table_v1.R` | Supplementary Table S12 (Proposition 1 against simulated mean G_i) |
| `gi_validation_ext_v1.R` | Extension: rows per subject (T = 2, 5, 10) and null signal |
| `gi_ext_table_v1.R` | Supplementary Table S18 |
| `fig_prop1_v1.R` | Figure 5 (accuracy of Proposition 1) |
| `diag_05_pooled_auroc_sim_v1.R` | Pooled-AUROC diagnostic simulation (Sections 2.3 and 3.7) |
| `diag05_table_v1.R` | Supplementary Table S17 |
| `rop_common_v1.R` | Shared learner, hyperparameter, and AUROC definitions for the ROP analyses |
| `run_rop_reruns_v1.R` | Runs the three ROP analyses below in order |
| `rop_tier1_analysis_v2.R` | Empirical illustration, primary configuration |
| `rop_tier2_sensitivity_v2.R` | Empirical illustration, secondary outcome and reduced predictor set |
| `rop_tables_figure_v1.R` | Table 3, Supplementary Table S9, Supplementary Figure S1 |
| `diag_05b_pooled_auroc_rop_v1.R` | Leave-pair-out and within-fold AUROC in the ROP cohort |
| `gi_rop_v1_1.R`, `gi_rop_summary_v1.R` | Generalized leverage in the ROP cohort (Supplementary Text S1) |
| `make_release_v1.R` | Assembles this release from the working folder |
| `make_results_archive_v1.R` | Assembles the Zenodo results deposit (DOI 10.5281/zenodo.25649798) |

## Data

The retinopathy of prematurity dataset (Srivatsa et al., 2022) cannot be shared because of institutional review board restrictions protecting patient privacy. The ROP scripts are provided so that the analysis can be inspected and applied to other data. All simulation results can be regenerated from the code; condition-level results and run logs are archived separately at Zenodo (DOI given in the manuscript).

## Related software

The cawCV R package (DOI: 10.5281/zenodo.20789601) implements subject-level cross-validation for clustered data.

## License

See `LICENSE`.

## Contact

Joseph L. Hagan, ScD, MSPH, Department of Pediatrics, Section of Neonatology, Baylor College of Medicine, Houston, Texas.
