# ==============================================================================
# 00_install_packages.R
# Installs required CRAN packages for the PDPH Neurology Survival & TCD Pipeline
# ==============================================================================

required_packages <- c(
  "dplyr", "tidyr", "tibble", "ggplot2", "patchwork",
  "survival", "survminer", "lme4", "lmerTest", "emmeans"
)

missing <- required_packages[!required_packages %in% rownames(installed.packages())]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required packages are already installed.")
}
