#!/usr/bin/env Rscript
# Fit PM2.5-adjusted PWAS limma models for the three NO2 exposure windows.


suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(limma)
  library(tibble)
})

project_dir <- normalizePath(Sys.getenv("NO2_OMICS_ROOT", getwd()), winslash = "/", mustWork = FALSE)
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
  protein_mat[!is.finite(protein_mat) | protein_mat <= 0] <- NA_real_
  protein_mat <- protein_mat[rowMeans(!is.na(protein_mat)) > 0.10, , drop = FALSE]
  log2(protein_mat)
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
  model_df <- trait_df %>% select(IID, all_of(model_vars)) %>% filter(IID %in% colnames(protein_mat)) %>% tidyr::drop_na()
  if (nrow(model_df) < 20L) stop("Too few complete samples for ", exposure_name, ".")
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
common_samples <- intersect(colnames(protein_mat), trait_df$IID)
if (!length(common_samples)) stop("No overlapping sample IDs between protein matrix and trait data.")
protein_mat <- protein_mat[, common_samples, drop = FALSE]
trait_df <- trait_df %>% filter(IID %in% common_samples)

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