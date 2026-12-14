# Initialize the renv environment and generate renv.lock.
# Run from the repository root with: Rscript renv/setup.R

if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

packages <- c(
  "ggplot2",
  "ggpubr",
  "patchwork",
  "readr",
  "dplyr",
  "tidyr",
  "stringr",
  "vegan",
  "gridExtra",
  "readxl",
  "pheatmap"
)

renv::install(packages, repos = "https://cloud.r-project.org")
renv::snapshot(prompt = FALSE)
