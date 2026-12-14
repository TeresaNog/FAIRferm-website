# renv project activation.
# The renv package is installed in the user library when first needed.
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}
renv::load()
