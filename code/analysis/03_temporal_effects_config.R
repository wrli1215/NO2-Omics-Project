#!/usr/bin/env Rscript
# Set approved inputs and parameters for standardized temporal-effect analysis.

project_dir <- normalizePath(Sys.getenv("NO2_OMICS_ROOT", getwd()), winslash = "/", mustWork = FALSE)
data_dir <- Sys.getenv("NO2_OMICS_CONTROLLED_DATA")
if (!nzchar(data_dir)) stop("Set NO2_OMICS_CONTROLLED_DATA to the approved controlled-data directory.")
result_dir <- Sys.getenv("NO2_OMICS_TEMPORAL_OUTPUT_DIR", file.path(project_dir, "results", "temporal_effects"))
source_cache_dir <- file.path(result_dir, "cache")
standardized_cache_dir <- file.path(result_dir, "standardized")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(standardized_cache_dir, recursive = TRUE, showWarnings = FALSE)

window_map <- data.frame(
  window = c("Short", "Mid", "Long"),
  term = c("Short-term", "Mid-term", "Long-term"),
  exposure = c("no2_0m", "no2_0y", "no2_10y"),
  color = c("#B55D60", "#5875A4", "#59A14F"),
  stringsAsFactors = FALSE
)

input_paths <- list(
  ewas_result_dir = Sys.getenv("NO2_OMICS_EWAS_RESULT_DIR", file.path(project_dir, "results", "EWAS")),
  pwas_result_dir = Sys.getenv("NO2_OMICS_PWAS_RESULT_DIR", file.path(project_dir, "results", "PWAS")),
  methylation_rdata = file.path(data_dir, "methy_3523.rdata"),
  protein_csv = file.path(data_dir, "Proteome_20220718.csv"),
  exposure_rdata = Sys.getenv("NO2_OMICS_EXPOSURE_FILE", file.path(data_dir, "data_df_no2_new.RData"))
)

thresholds <- list(ewas_fdr = 0.05, pwas_fdr = 0.05, pwas_abs_effect = 0.01)
cache_options <- list(reuse_cache = identical(Sys.getenv("NO2_OMICS_REUSE_CACHE", "1"), "1"))