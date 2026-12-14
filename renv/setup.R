# Update the project's renv library and lockfile.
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

renv::install(packages)
renv::snapshot(type = "all", prompt = FALSE)
