# ==============================================================================
# 00_generate_synthetic_pdph.R
# Generates a 100% synthetic randomized controlled trial dataset (n = 90;
# 45 SPGB vs 45 GON/LONB) for Post-Dural Puncture Headache (PDPH) evaluating:
#   - Time-to-event headache relief (Upright NRS <= 3 over 48 hours)
#   - Longitudinal Upright & Supine NRS pain trajectories
#   - Longitudinal Transcranial Doppler (TCD) MCA Mean Flow Velocity (cm/s)
# Zero real patient or client records are used.
# ==============================================================================

set.seed(2026)

n_arm <- 45
n <- 2 * n_arm
dir.create("data", recursive = TRUE, showWarnings = FALSE)

patient_id <- sprintf("PDPH-%03d", seq_len(n))
group      <- rep(c("SPGB", "GON_LONB"), each = n_arm)
is_gon     <- as.integer(group == "GON_LONB")
age        <- round(pmin(48, pmax(20, rnorm(n, 31, 6.2))), 0)
bmi        <- round(pmin(38, pmax(20, rnorm(n, 28.4, 3.8))), 1)

# Patient-level random intercepts
u_up  <- rnorm(n, 0, 0.75)
u_sup <- rnorm(n, 0, 0.60)
u_tcd <- rnorm(n, 0, 5.5)

# Longitudinal Upright NRS (0-10) at Baseline, 0.5h, 2h, 6h, 12h, 24h, 48h
nrs_tps <- c("0h", "0.5h", "2h", "6h", "12h", "24h", "48h")
up_spgb <- c(7.8, 5.6, 4.7, 4.1, 3.6, 3.1, 2.5)
up_diff <- c(0.0,-0.9,-1.2,-1.1,-0.9,-0.7,-0.4)

up_mat <- sapply(seq_along(nrs_tps), function(j) {
  round(pmin(10, pmax(0, up_spgb[j] + up_diff[j] * is_gon + u_up + rnorm(n, 0, 0.85))), 0)
})
colnames(up_mat) <- paste0("Upright_NRS_", nrs_tps)

# Longitudinal Supine NRS (0-10)
sup_spgb <- c(4.2, 3.0, 2.5, 2.1, 1.8, 1.5, 1.2)
sup_diff <- c(0.0,-0.5,-0.7,-0.6,-0.5,-0.3,-0.2)

sup_mat <- sapply(seq_along(nrs_tps), function(j) {
  round(pmin(10, pmax(0, sup_spgb[j] + sup_diff[j] * is_gon + u_sup + rnorm(n, 0, 0.65))), 0)
})
colnames(sup_mat) <- paste0("Supine_NRS_", nrs_tps)

# Longitudinal TCD MCA Mean Flow Velocity (cm/s) at 0h, 2h, 24h, 48h
# (Elevated baseline MFV due to compensatory cerebral vasodilation/venous engorgement, normalizing after block)
tcd_tps  <- c("0h", "2h", "24h", "48h")
tcd_spgb <- c(76, 68, 63, 59)
tcd_diff <- c( 0, -5, -6, -4)

tcd_mat <- sapply(seq_along(tcd_tps), function(j) {
  round(pmin(115, pmax(38, tcd_spgb[j] + tcd_diff[j] * is_gon + u_tcd + rnorm(n, 0, 3.8))), 1)
})
colnames(tcd_mat) <- paste0("TCD_MFV_", tcd_tps)

# Time-to-Event: First time achieving clinically meaningful relief (Upright NRS <= 3)
# Continuous time in hours (censored at 48h)
rate <- exp(-2.55 + 0.68 * is_gon - 0.14 * (up_mat[, 1] - 7.8) + 0.01 * (age - 31))
raw_time <- rexp(n, rate = rate)
time_to_relief_hr <- round(pmin(48, pmax(0.5, raw_time)), 1)
relief_event      <- as.integer(raw_time <= 48)

pdph_df <- cbind(
  data.frame(
    patient_id, group, age, bmi,
    time_to_relief_hr, relief_event,
    stringsAsFactors = FALSE
  ),
  as.data.frame(up_mat),
  as.data.frame(sup_mat),
  as.data.frame(tcd_mat)
)

out_path <- file.path("data", "synthetic_pdph_tcd_rct.csv")
write.csv(pdph_df, out_path, row.names = FALSE)
cat(sprintf("Synthetic PDPH RCT (n = %d; Relief events = %d [%.1f%%]) saved to: %s\n",
            n, sum(relief_event), 100 * mean(relief_event), out_path))
