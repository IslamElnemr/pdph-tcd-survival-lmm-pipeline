# ==============================================================================
# 01_survival_and_tcd_lmm.R
# Neurology / Headache RCT Biostatistics Pipeline:
#   1. Kaplan-Meier cumulative probability of headache relief (NRS <= 3) + Log-Rank
#   2. Univariable & Multivariable Cox Proportional Hazards + Schoenfeld PH test
#   3. Baseline-adjusted Linear Mixed-Effects Models for Upright NRS, Supine NRS,
#      and Transcranial Doppler (TCD) MCA Mean Flow Velocity (lme4/lmerTest/emmeans)
#   4. Publication-ready 300-dpi figures with solid white backgrounds
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(survminer)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

tables_dir <- file.path("output", "tables")
fig_dir    <- file.path("output", "figures")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,    recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_pdph_tcd_rct.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    patient_id = factor(patient_id),
    group      = factor(group, levels = c("SPGB", "GON_LONB"), labels = c("SPGB", "GON/LONB"))
  )

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

# ------------------------------------------------------------------------------
# 1. Time-to-Event Analysis: Kaplan-Meier, Log-Rank & Cox PH Regression
# ------------------------------------------------------------------------------
km_fit  <- survfit(Surv(time_to_relief_hr, relief_event) ~ group, data = dat)
lr_test <- survdiff(Surv(time_to_relief_hr, relief_event) ~ group, data = dat)
lr_p    <- 1 - pchisq(lr_test$chisq, df = length(lr_test$n) - 1)

cox_uni <- coxph(Surv(time_to_relief_hr, relief_event) ~ group, data = dat)
cox_adj <- coxph(Surv(time_to_relief_hr, relief_event) ~ group + age + Upright_NRS_0h + TCD_MFV_0h, data = dat)
ph_test <- cox.zph(cox_adj)

extract_cox <- function(mod, label) {
  s <- summary(mod)
  tibble(
    Model    = label,
    Variable = rownames(s$coefficients),
    HR       = round(s$conf.int[, "exp(coef)"], 2),
    CI_low   = round(s$conf.int[, "lower .95"], 2),
    CI_high  = round(s$conf.int[, "upper .95"], 2),
    p_value  = fmt_p(s$coefficients[, "Pr(>|z|)"])
  )
}

table_cox <- bind_rows(
  extract_cox(cox_uni, "Univariable Cox PH"),
  extract_cox(cox_adj, "Multivariable Adjusted Cox PH")
)
write.csv(table_cox, file.path(tables_dir, "Table1_Cox_PH_time_to_relief.csv"), row.names = FALSE)
write.csv(as.data.frame(ph_test$table) %>% rownames_to_column("Term"),
          file.path(tables_dir, "Table2_Schoenfeld_PH_assumption.csv"), row.names = FALSE)

# Figure 1: Kaplan-Meier Cumulative Probability of Relief (fun = "event") + Risk Table
uni_hr  <- summary(cox_uni)$conf.int[1, ]
annot_txt <- sprintf(
  "Log-rank p = %s\nHR = %.2f (95%% CI %.2f to %.2f)\nPH global p = %s",
  fmt_p(lr_p), uni_hr["exp(coef)"], uni_hr["lower .95"], uni_hr["upper .95"],
  fmt_p(ph_test$table["GLOBAL", "p"])
)

km_plot <- ggsurvplot(
  km_fit,
  data              = dat,
  fun               = "event",
  risk.table        = TRUE,
  risk.table.title  = "Number at risk (without relief)",
  risk.table.height = 0.26,
  conf.int          = TRUE,
  conf.int.alpha    = 0.16,
  palette           = c("#D55E00", "#0072B2"),
  linetype          = c("dashed", "solid"),
  legend.title      = "",
  legend.labs       = c("SPGB (n = 45)", "GON/LONB (n = 45)"),
  xlim              = c(0, 48),
  break.time.by     = 6,
  xlab              = "Time Since Block (hours)",
  ylab              = "Cumulative Probability of Headache Relief (NRS <= 3)",
  ggtheme           = theme_classic(base_size = 12) +
    theme(plot.background = element_rect(fill = "white", color = NA)),
  tables.theme      = theme_classic(base_size = 10.5) +
    theme(plot.background = element_rect(fill = "white", color = NA))
)

km_plot$plot <- km_plot$plot +
  annotate("text", x = 47, y = 0.14, label = annot_txt, hjust = 1, vjust = 0, size = 3.7, color = "#1E293B")

png(file.path(fig_dir, "Figure1_KM_time_to_relief.png"), width = 2700, height = 2100, res = 300, bg = "white")
print(km_plot)
dev.off()

# ------------------------------------------------------------------------------
# 2. Longitudinal Linear Mixed-Effects Models (Upright NRS, Supine NRS, TCD MFV)
# ------------------------------------------------------------------------------
fit_lmm_block <- function(data, prefix, tps) {
  cols      <- paste0(prefix, "_", tps)
  base_col  <- cols[1]
  post_cols <- cols[-1]
  post_tps  <- tps[-1]

  long <- data %>%
    mutate(baseline_val = .data[[base_col]]) %>%
    select(patient_id, group, age, bmi, baseline_val, all_of(post_cols)) %>%
    pivot_longer(cols = all_of(post_cols), names_to = "timepoint", values_to = "val") %>%
    mutate(timepoint = factor(timepoint, levels = post_cols, labels = post_tps))

  mod <- lmerTest::lmer(val ~ group * timepoint + baseline_val + (1 | patient_id), data = long, REML = TRUE)
  aov <- as.data.frame(anova(mod, type = 3, ddf = "Satterthwaite")) %>% rownames_to_column("Term")
  emm <- emmeans::emmeans(mod, ~ group | timepoint)
  con <- summary(emmeans::contrast(emm, method = "revpairwise", adjust = "holm"), infer = c(TRUE, TRUE)) %>%
    as.data.frame()
  list(model = mod, anova = aov, contrasts = con)
}

nrs_tps <- c("0h", "0.5h", "2h", "6h", "12h", "24h", "48h")
tcd_tps <- c("0h", "2h", "24h", "48h")

lmm_up  <- fit_lmm_block(dat, "Upright_NRS", nrs_tps)
lmm_sup <- fit_lmm_block(dat, "Supine_NRS",  nrs_tps)
lmm_tcd <- fit_lmm_block(dat, "TCD_MFV",     tcd_tps)

write.csv(lmm_up$contrasts,  file.path(tables_dir, "Table3_Upright_NRS_LMM_Holm.csv"), row.names = FALSE)
write.csv(lmm_sup$contrasts, file.path(tables_dir, "Table4_Supine_NRS_LMM_Holm.csv"),  row.names = FALSE)
write.csv(lmm_tcd$contrasts, file.path(tables_dir, "Table5_TCD_MFV_LMM_Holm.csv"),     row.names = FALSE)

# Figure 2: 3-Panel Longitudinal Trajectories (Solid White Background)
grp_cols <- c("SPGB" = "#D55E00", "GON/LONB" = "#0072B2")
clean_theme <- theme_classic(base_size = 11.5) +
  theme(
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 11.5, color = "#1B365D")
  )

make_panel <- function(data, prefix, tps, ylab, title_txt, ref_line = NULL) {
  cols <- paste0(prefix, "_", tps)
  summ <- data %>%
    select(group, all_of(cols)) %>%
    pivot_longer(-group, names_to = "tp", values_to = "val") %>%
    mutate(tp = factor(tp, levels = cols, labels = tps)) %>%
    group_by(group, tp) %>%
    summarise(
      n_obs = sum(!is.na(val)),
      m     = mean(val, na.rm = TRUE),
      ci    = qt(0.975, df = pmax(1, n_obs - 1)) * sd(val, na.rm = TRUE) / sqrt(n_obs),
      .groups = "drop"
    )
  p <- ggplot(summ, aes(x = tp, y = m, color = group, group = group, shape = group)) +
    geom_line(linewidth = 1.15, position = position_dodge(width = 0.16)) +
    geom_errorbar(aes(ymin = m - ci, ymax = m + ci), width = 0.15, linewidth = 0.75,
                  position = position_dodge(width = 0.16)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.16)) +
    scale_color_manual(values = grp_cols, name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    labs(x = "Timepoint", y = ylab, title = title_txt) +
    clean_theme
  if (!is.null(ref_line)) p <- p + geom_hline(yintercept = ref_line, linetype = "dashed", color = "grey50")
  p
}

p1 <- make_panel(dat, "Upright_NRS", nrs_tps, "Upright NRS (0-10)", "A. Upright Headache Intensity", ref_line = 3)
p2 <- make_panel(dat, "Supine_NRS",  nrs_tps, "Supine NRS (0-10)",  "B. Supine Headache Intensity")
p3 <- make_panel(dat, "TCD_MFV",     tcd_tps, "MCA MFV (cm/s)",     "C. Transcranial Doppler MCA-MFV")

fig2 <- (p1 | p2 | p3) + plot_layout(guides = "collect") & theme(legend.position = "top")
ggsave(file.path(fig_dir, "Figure2_PDPH_longitudinal_trajectories.png"), fig2, width = 13.5, height = 4.8, dpi = 300, bg = "white")

cat("PDPH Survival & TCD LMM analysis complete! Outputs saved to output/\n")
cat(sprintf("Log-rank p = %s | Univariable Cox HR = %.2f (95%% CI %.2f-%.2f)\n",
            fmt_p(lr_p), uni_hr["exp(coef)"], uni_hr["lower .95"], uni_hr["upper .95"]))
