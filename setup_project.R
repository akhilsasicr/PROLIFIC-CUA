# ==============================================================================
# PROLIFIC CUA — setup_project.R
# ==============================================================================
# Bootstraps the environment, ensuring correct paths and loading common packages.
# Run this script before running anything else.
# ==============================================================================

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(ggplot2)
})

# Create standard directories if missing
dirs <- c("data/inputs", "R/engines", "R/validation", "outputs/figures", "outputs/tables")
for (d in dirs) {
  if (!dir.exists(here::here(d))) {
    dir.create(here::here(d), recursive = TRUE, showWarnings = FALSE)
  }
}

cat("PROLIFIC CUA environment initialized.\n")
cat("Working directory:", here::here(), "\n")
