# ==============================================================================
# run_all.R
# One-click runner for the PDPH Neurology Survival & TCD LMM Pipeline.
# ==============================================================================

message("Step 1/2: Generating synthetic PDPH + TCD RCT dataset (n = 90)...")
source(file.path("R", "00_generate_synthetic_pdph.R"))

message("Step 2/2: Running Survival (KM/Cox) & Longitudinal Mixed-Effects Models...")
source(file.path("R", "01_survival_and_tcd_lmm.R"))

message("Pipeline finished successfully!")
