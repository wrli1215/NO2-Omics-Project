#!/usr/bin/env Rscript
# Fit PM2.5-adjusted PWAS limma models for the three NO2 exposure windows.


suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(limma)
  library(tibble)
})

# Preprocess FOT-normalized protein abundance for PWAS and temporal standardization.
preprocess_protein <- function(protein_mat, zero_is_missing = TRUE) {
  protein_mat <- as.matrix(protein_mat)
  storage.mode(protein_mat) <- "numeric"
  protein_mat[!is.finite(protein_mat)] <- NA_real_
  if (any(protein_mat < 0, na.rm = TRUE)) stop("FOT abundance must be non-negative.")
  if (isTRUE(zero_is_missing)) protein_mat[protein_mat == 0] <- NA_real_

  keep <- rowMeans(is.na(protein_mat)) <= 0.90
  protein_mat <- protein_mat[keep, , drop = FALSE]
  if (!nrow(protein_mat)) stop("No proteins remain after missingness filtering.")

  for (i in seq_len(nrow(protein_mat))) {
    observed <- protein_mat[i, is.finite(protein_mat[i, ])]
    if (!length(observed)) stop("A retained protein has no valid observed abundance.")
    protein_mat[i, is.na(protein_mat[i, ])] <- min(observed)
  }
  log2(protein_mat + 1)
}

read_zero_is_missing <- function() {
  value <- Sys.getenv("NO2_OMICS_PROTEIN_ZERO_IS_MISSING", "1")
  if (!value %in% c("0", "1")) stop("NO2_OMICS_PROTEIN_ZERO_IS_MISSING must be 0 or 1.")
  identical(value, "1")
}

##main model
project_dir <- normalizePath(Sys.getenv("NO2_OMICS_ROOT", getwd()), winslash = "/", mustWork = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]), winslash = "/", mustWork = FALSE))
source(file.path(script_dir, "..", "utils", "preprocess_protein.R"))
data_dir <- Sys.getenv("NO2_OMICS_CONTROLLED_DATA")
output_dir <- Sys.getenv("NO2_OMICS_OUTPUT_DIR", file.path(project_dir, "results", "PWAS"))
if (!nzchar(data_dir)) stop("Set NO2_OMICS_CONTROLLED_DATA to the approved controlled-data directory.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

protein_file <- file.path(data_dir, "Proteome_20220718.csv")
trait_file <- file.path(data_dir, "trait.Rdata")
exposure_file <- Sys.getenv("NO2_OMICS_EXPOSURE_FILE", file.path(data_dir, "no2_pm25.RData"))
if (!all(file.exists(c(protein_file, trait_file, exposure_file)))) stop("Missing controlled PWAS input(s).")

exposure_windows <- c(short = "no2_0m", mid = "no2_0y", long = "no2_10y")
covariates <- c("Age", "Sex", "Smoker", "smoke_pack_year", "Batch", "Region", "BMI", paste0("SNPPC", 1:10))
fdr_cutoff <- 0.05
effect_cutoff <- 0.01
factor_covariates <- c("Sex", "Smoker", "Batch", "Region")

load_rdata_object <- function(path, env_name = "", predicate = function(x) TRUE) {
  env <- new.env(parent = emptyenv())
  loaded <- load(path, envir = env)
  if (nzchar(env_name)) {
    if (!env_name %in% loaded) stop("Requested object was not found in ", path, ": ", env_name)
    return(env[[env_name]])
  }
  candidates <- loaded[vapply(loaded, function(nm) predicate(env[[nm]]), logical(1))]
  if (length(candidates) != 1L) stop("Set the appropriate NO2_OMICS_*_OBJECT variable for ", path)
  env[[candidates]]
}

normalize_id_column <- function(df) {
  id_col <- intersect(c("IID", "ID", "eid", "sample_id"), names(df))[1]
  if (is.na(id_col)) stop("No sample-ID column was found.")
  names(df)[names(df) == id_col] <- "IID"
  df
}

read_protein_matrix <- function(path) {
  protein_df <- normalize_id_column(fread(path, data.table = FALSE, check.names = FALSE))
  protein_mat <- t(as.matrix(column_to_rownames(protein_df, "IID")))
  storage.mode(protein_mat) <- "numeric"
  preprocess_protein(protein_mat, zero_is_missing = read_zero_is_missing())
}

merge_exposure <- function(trait_df, exposure_path) {
  exposure <- as.data.frame(load_rdata_object(
    exposure_path,
    Sys.getenv("NO2_OMICS_EXPOSURE_OBJECT", ""),
    function(x) (is.data.frame(x) || is.data.table(x)) && all(unname(exposure_windows) %in% names(x))
  ), check.names = FALSE)
  exposure <- normalize_id_column(exposure)
  left_join(trait_df, exposure, by = "IID", suffix = c("", ".exposure"))
}

find_pm_covariate <- function(exposure_name, trait_df) {
  candidates <- c(sub("^no2", "pm25", exposure_name), sub("^no2", "pm2.5", exposure_name), sub("^no2", "PM25", exposure_name), sub("^no2", "PM2.5", exposure_name))
  hit <- intersect(candidates, names(trait_df))
  if (!length(hit)) stop("No corresponding-window PM2.5 covariate found for ", exposure_name, ".")
  hit[[1]]
}

fit_one_exposure <- function(protein_mat, trait_df, exposure_name, window_label) {
  pm_var <- find_pm_covariate(exposure_name, trait_df)
  model_vars <- c(exposure_name, pm_var, covariates)
  missing_vars <- setdiff(model_vars, names(trait_df))
  if (length(missing_vars)) stop("Missing model variable(s): ", paste(missing_vars, collapse = ", "))
  model_df <- trait_df %>% select(IID, all_of(model_vars)) %>% filter(IID %in% colnames(protein_mat))
  model_df[factor_covariates] <- lapply(model_df[factor_covariates], as.factor)
  numeric_model_vars <- setdiff(model_vars, factor_covariates)
  model_df[numeric_model_vars] <- lapply(model_df[numeric_model_vars], as.numeric)
  if (anyNA(model_df)) stop("Missing primary-model values for ", exposure_name, "; no covariate values are silently dropped.")
  design <- model.matrix(as.formula(paste("~ 0 +", paste(model_vars, collapse = " + "))), data = model_df)
  fit <- eBayes(lmFit(protein_mat[, model_df$IID, drop = FALSE], design))
  topTable(fit, coef = exposure_name, number = Inf, sort.by = "none", adjust.method = "BH") %>%
    rownames_to_column("IID") %>%
    mutate(protein = IID, exposure = exposure_name, window = window_label, n = nrow(model_df), pm25_adjustment = pm_var, significant = adj.P.Val < fdr_cutoff & abs(logFC) >= effect_cutoff) %>%
    relocate(exposure, window, IID, protein, n, pm25_adjustment, significant)
}

protein_mat <- read_protein_matrix(protein_file)
trait_df <- normalize_id_column(as.data.frame(load_rdata_object(
  trait_file,
  Sys.getenv("NO2_OMICS_TRAIT_OBJECT", ""),
  function(x) is.data.frame(x) || is.data.table(x)
), check.names = FALSE))
trait_df <- merge_exposure(trait_df, exposure_file)
if (!all(unname(exposure_windows) %in% names(trait_df))) stop("Prepared NO2 exposure columns are required.")
paired_file <- file.path(data_dir, "paired_analysis_sample_ids.csv")
if (!file.exists(paired_file)) stop("Missing paired analysis ID file: ", paired_file)
paired <- fread(paired_file, data.table = FALSE)
if (!identical(names(paired), "IID") || anyDuplicated(paired$IID) || anyNA(paired$IID)) stop("paired_analysis_sample_ids.csv must contain one unique, non-missing IID column.")
paired_ids <- as.character(paired$IID)
if (length(setdiff(paired_ids, colnames(protein_mat))) || length(setdiff(paired_ids, trait_df$IID))) stop("Paired IDs must be present in protein, trait and exposure inputs.")
protein_mat <- protein_mat[, paired_ids, drop = FALSE]
trait_df <- trait_df %>% filter(IID %in% paired_ids) %>% slice(match(paired_ids, IID))
if (!identical(as.character(trait_df$IID), paired_ids)) stop("Paired PWAS sample IDs could not be aligned.")
if (nrow(trait_df) != 2587L) message("Paired PWAS cohort contains ", nrow(trait_df), " participants; the formal cohort is 2587.")
message("Paired PWAS cohort: ", nrow(trait_df), " participants.")

results <- lapply(names(exposure_windows), function(window_label) {
  exposure_name <- unname(exposure_windows[window_label])
  fit_one_exposure(protein_mat, trait_df, exposure_name, window_label)
})
all_results <- bind_rows(results)
fwrite(all_results, file.path(output_dir, "PWAS_NO2_short_mid_long_full_results.csv"))
fwrite(all_results[all_results$significant, ], file.path(output_dir, "PWAS_NO2_short_mid_long_significant_FDR005_absFC001.csv"))
for (exposure_name in unname(exposure_windows)) {
  window_result <- all_results[all_results$exposure == exposure_name, ]
  fwrite(window_result, file.path(output_dir, paste0(exposure_name, "_Basic+PM2.5.csv")))
  fwrite(window_result[window_result$significant, ], file.path(output_dir, paste0(exposure_name, "_significant_FDR005_absFC001.csv")))
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
