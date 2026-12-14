# Initialise a reproducible renv environment for FAIRferm.
# Run from the repository root with: Rscript setup-renv.R

if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

# Create the project-local renv infrastructure (.Rprofile, renv/activate.R,
# and an initial lockfile) without prompting to restart the R session.
renv::init(bare = TRUE, restart = FALSE)

# Direct dependencies used across the four analysis scripts.
packages <- c(
  "dplyr",
  "ggplot2",
  "ggpubr",
  "gridExtra",
  "patchwork",
  "pheatmap",
  "readr",
  "readxl",
  "stringr",
  "tidyr",
  "vegan"
)

renv::install(packages)
renv::snapshot(prompt = FALSE)

message(
  "renv setup complete. Commit .Rprofile, renv/activate.R, renv.lock, ",
  "and renv/settings.json to version control."
)
