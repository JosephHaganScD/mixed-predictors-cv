###############################################################################
# config_local_TEMPLATE.R  (mixed-predictors-cv repository)
#
# ONE-TIME SETUP: copy this file to config_local.R (same folder) and edit the
# paths below. config_local.R is listed in .gitignore, so your machine-specific
# paths never reach GitHub. This is the only file you should ever need to edit
# to run the scripts in scripts/.
###############################################################################

# Local copy of this repository (folder that contains dgm.R, learners.R, ...)
REPO_DIR <- "C:/path/to/mixed-predictors-cv"

# Optional: where results are written. Delete or comment out this line to use
# <REPO_DIR>/results (the default). Use a separate location only if outputs
# are large or should stay out of the repository folder.
# RESULTS_ROOT <- "C:/simulations/mixed predictors"

# Run mode for scripts that have one (e.g., gi_validation_v1.R):
# "shakedown" (default if this line is absent) or "full".
# RUN_MODE <- "shakedown"

# ROP data file (used by scripts/gi_rop_v1.R; never committed to GitHub).
# ROP_DATA_FILE <- "C:/path/to/final daily data.csv"
