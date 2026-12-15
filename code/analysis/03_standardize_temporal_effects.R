#!/usr/bin/env Rscript
# Standardize EWAS and PWAS effect estimates across exposure windows for Figure 4.


script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/")) else normalizePath(getwd(), winslash = "/")
source(file.path(script_dir, "03_temporal_effects_config.R"))
source(file.path(script_dir, "..", "utils", "preprocess_protein.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

paired_ids_file <- file.path(data_dir, "paired_analysis_sample_ids.csv")
if (!file.exists(paired_ids_file)) stop("Missing paired analysis ID file: ", paired_ids_file)
paired_ids <- fread(paired_ids_file, data.table = FALSE)
if (!identical(names(paired_ids), "IID") || anyDuplicated(paired_ids$IID) || anyNA(paired_ids$IID)) stop("paired_analysis_sample_ids.csv must contain one unique, non-missing IID column.")
paired_ids <- as.character(paired_ids$IID)
qc_lines <- character()
add_qc <- function(...) {
  qc_lines <<- c(qc_lines, paste0(...))
  message(paste0(...))
}

safe_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  as.numeric(IQR(x, na.rm = TRUE))
}

cache_file <- function(...) file.path(source_cache_dir, ...)
std_cache_file <- function(...) file.path(standardized_cache_dir, ...)

standardized_outputs <- c(
  EWAS = file.path(result_dir, "EWAS_standardized_effects.csv"),
  PWAS = file.path(result_dir, "PWAS_standardized_effects.csv"),
  combined = file.path(result_dir, "combined_standardized_effects.csv")
)
standardized_cache_outputs <- c(
  EWAS = std_cache_file("EWAS_standardized_effects.csv"),
  PWAS = std_cache_file("PWAS_standardized_effects.csv"),
  combined = std_cache_file("combined_standardized_effects.csv")
)

copy_cached_standardized_tables <- function() {
  for (nm in names(standardized_cache_outputs)) {
    if (file.exists(standardized_cache_outputs[[nm]])) {
      file.copy(standardized_cache_outputs[[nm]], standardized_outputs[[nm]], overwrite = TRUE)
    }
  }
}

read_ewas_result <- function(exposure) {
  path <- file.path(input_paths$ewas_result_dir, paste0(exposure, ".txt"))
  if (!file.exists(path)) stop("Missing EWAS result: ", path, call. = FALSE)
  dt <- fread(path, data.table = FALSE)
  dt %>%
    transmute(
      feature_id = IID,
      CpG_ID = IID,
      Chromosome = chr,
      Position = pos,
      beta_raw = as.numeric(logFC),
      SE_raw = abs(as.numeric(logFC) / as.numeric(t)),
      z_or_t_statistic = as.numeric(t),
      P_value = as.numeric(P.Value),
      FDR = as.numeric(adj.P.Val)
    )
}

read_pwas_result <- function(exposure) {
  path <- file.path(input_paths$pwas_result_dir, paste0(exposure, "_Basic+PM2.5.csv"))
  if (!file.exists(path)) stop("Missing PWAS result: ", path, call. = FALSE)
  dt <- fread(path, data.table = FALSE)
  id_col <- intersect(c("IID", "protein"), names(dt))[1]
  if (is.na(id_col)) stop("PWAS result must contain IID or protein.")
  dt %>% transmute(
    feature_id = .data[[id_col]], protein = .data[[id_col]], gene_symbol = .data[[id_col]],
    beta_raw = as.numeric(logFC), SE_raw = abs(as.numeric(logFC) / as.numeric(t)),
    z_or_t_statistic = as.numeric(t), P_value = as.numeric(P.Value), FDR = as.numeric(adj.P.Val)
  )
}
load_exposure_table <- function() {
  path <- input_paths$exposure_rdata
  if (!file.exists(path)) stop("Missing exposure table: ", path, call. = FALSE)
  env <- new.env(parent = emptyenv())
  loaded <- load(path, envir = env)
  candidates <- loaded[vapply(loaded, function(nm) {
    obj <- env[[nm]]
    (is.data.frame(obj) || is.data.table(obj)) && all(window_map$exposure %in% names(obj))
  }, logical(1))]
  if (length(candidates) != 1L) stop("Exposure RData must contain exactly one table with the three NO2 windows.")
exposure_df <- as.data.frame(env[[candidates]])
  id_col <- intersect(c("IID", "ID", "eid", "sample_id"), names(exposure_df))[1]
  if (is.na(id_col)) stop("Exposure table has no sample-ID column.")
  names(exposure_df)[names(exposure_df) == id_col] <- "IID"
  if (length(setdiff(paired_ids, exposure_df$IID))) stop("Paired IDs are absent from exposure data.")
  exposure_df[match(paired_ids, exposure_df$IID), , drop = FALSE]
}
compute_reference_iqr <- function(exposure_df) {
  iqr_cache <- cache_file("reference_exposure_IQR.csv")
  if (cache_options$reuse_cache && file.exists(iqr_cache)) {
    cached <- fread(iqr_cache, data.table = FALSE)
    out <- setNames(cached$exposure_IQR_reference, cached$window)
    add_qc("Reference exposure IQR loaded from cache: ", iqr_cache)
    return(out)
  }

  if (is.null(exposure_df)) {
    out <- setNames(rep(NA_real_, nrow(window_map)), window_map$window)
  } else {
    out <- sapply(window_map$exposure, function(x) safe_iqr(as.numeric(exposure_df[[x]])))
    names(out) <- window_map$window
  }
  fwrite(
    data.frame(window = names(out), exposure = window_map$exposure, exposure_IQR_reference = unname(out)),
    iqr_cache
  )
  add_qc("Reference exposure IQR cached to: ", iqr_cache)
  out
}

read_sd_cache <- function(path, features, label) {
  if (!cache_options$reuse_cache || !file.exists(path)) return(NULL)
  cached <- fread(path, data.table = FALSE)
  if (!all(c("feature_id", "outcome_SD") %in% names(cached))) return(NULL)
  sd_vec <- setNames(as.numeric(cached$outcome_SD), cached$feature_id)
  out <- setNames(rep(NA_real_, length(features)), features)
  present <- intersect(features, names(sd_vec))
  out[present] <- sd_vec[present]
  add_qc(label, " outcome SD loaded from cache: ", path)
  add_qc(label, " outcome SD cache coverage for requested features: ", sum(!is.na(out)), " / ", length(out))
  return(out)
}

write_sd_cache <- function(path, sd_vec, label) {
  fwrite(data.frame(feature_id = names(sd_vec), outcome_SD = unname(sd_vec)), path)
  add_qc(label, " outcome SD cached to: ", path)
}

compute_ewas_outcome_sd <- function(features) {
  sd_cache <- cache_file("EWAS_outcome_SD_beta_values.csv")
  cached <- read_sd_cache(sd_cache, features, "EWAS")
  if (!is.null(cached)) return(cached)

  if (!file.exists(input_paths$methylation_rdata)) stop("EWAS methylation matrix is required for outcome-SD standardization.")
  if (Sys.getenv("TEMPORAL_EFFECTS_BUILD_EWAS_SD", "0") != "1") stop("Set TEMPORAL_EFFECTS_BUILD_EWAS_SD=1 when the EWAS SD cache is unavailable.")
add_qc("Loading methylation matrix for EWAS outcome SD: ", input_paths$methylation_rdata)
  add_qc("This is the slow step; the result will be cached and reused on later runs.")
  env <- new.env(parent = emptyenv())
  loaded <- load(input_paths$methylation_rdata, envir = env)
  obj_name <- loaded[1]
beta <- env[[obj_name]]
  if (length(setdiff(paired_ids, colnames(beta)))) stop("Paired IDs are absent from the methylation matrix.")
  beta <- beta[, paired_ids, drop = FALSE]
  present <- intersect(features, rownames(beta))
  out <- setNames(rep(NA_real_, length(features)), features)
  if (length(present) > 0) {
    out[present] <- apply(beta[present, , drop = FALSE], 1, sd, na.rm = TRUE)
  }
  rm(beta, env); gc()
  add_qc("EWAS outcome scale: beta values from object '", obj_name, "'. Outcome SD computed for ",
         sum(!is.na(out)), " / ", length(out), " CpGs.")
  write_sd_cache(sd_cache, out, "EWAS")
  out
}

compute_pwas_outcome_sd <- function(features) {
  sd_cache <- cache_file("PWAS_outcome_SD_log2protein_plus1.csv")
  cached <- read_sd_cache(sd_cache, features, "PWAS")
  if (!is.null(cached)) return(cached)

  if (!file.exists(input_paths$protein_csv)) stop("PWAS protein matrix is required for outcome-SD standardization.")
add_qc("Loading protein matrix for PWAS outcome SD: ", input_paths$protein_csv)
  protein <- fread(input_paths$protein_csv, data.table = FALSE, check.names = FALSE)
  id_col <- intersect(c("ID", "IID", "protein"), names(protein))[1]
  if (is.na(id_col)) {
    add_qc("Could not identify protein matrix ID column. PWAS outcome SD will be NA.")
    return(setNames(rep(NA_real_, length(features)), features))
  }
  rownames(protein) <- protein[[id_col]]
  protein[[id_col]] <- NULL
protein_mat <- t(as.matrix(protein))
  if (length(setdiff(paired_ids, colnames(protein_mat)))) stop("Paired IDs are absent from the protein matrix.")
  protein_mat <- protein_mat[, paired_ids, drop = FALSE]
  storage.mode(protein_mat) <- "numeric"
  protein_mat <- preprocess_protein(protein_mat, zero_is_missing = read_zero_is_missing())
  present <- intersect(features, rownames(protein_mat))
  out <- setNames(rep(NA_real_, length(features)), features)
  if (length(present) > 0) {
    out[present] <- apply(protein_mat[present, , drop = FALSE], 1, sd, na.rm = TRUE)
  }
  rm(protein, protein_mat); gc()
  add_qc("PWAS outcome scale: log2 protein abundance after >10% observed-value QC. Outcome SD computed for ",
         sum(!is.na(out)), " / ", length(out), " proteins.")
  write_sd_cache(sd_cache, out, "PWAS")
  out
}

build_standardized_table <- function(omics, exposure_df, ref_iqr) {
  result_list <- lapply(seq_len(nrow(window_map)), function(i) {
    exposure <- window_map$exposure[i]
    window <- window_map$window[i]
    term <- window_map$term[i]
    if (omics == "EWAS") {
      dat <- read_ewas_result(exposure)
      dat$Gene_symbol <- NA_character_
      dat$significant <- dat$FDR < thresholds$ewas_fdr
    } else {
      dat <- read_pwas_result(exposure)
      dat$significant <- dat$FDR < thresholds$pwas_fdr & abs(dat$beta_raw) >= thresholds$pwas_abs_effect
    }
    dat$window <- window
    dat$term <- term
    dat$exposure <- exposure
    dat
  })

  dat <- bind_rows(result_list)
  features <- unique(dat$feature_id)
  outcome_sd <- if (omics == "EWAS") compute_ewas_outcome_sd(features) else compute_pwas_outcome_sd(features)
  sample_iqr <- compute_reference_iqr(exposure_df)

  dat %>%
    mutate(
      exposure_IQR_sample = unname(sample_iqr[window]),
      exposure_IQR_reference = unname(ref_iqr[window]),
      outcome_SD = unname(outcome_sd[feature_id]),
      beta_std_within = beta_raw * exposure_IQR_sample / outcome_SD,
      SE_std_within = SE_raw * exposure_IQR_sample / outcome_SD,
      abs_beta_std_within = abs(beta_std_within),
      beta_std_cross = beta_raw * exposure_IQR_reference / outcome_SD,
      SE_std_cross = SE_raw * exposure_IQR_reference / outcome_SD,
      abs_beta_std_cross = abs(beta_std_cross)
    )
}

make_analysis_sets <- function(dat) {
  all_common <- dat %>%
    count(feature_id, name = "n_windows") %>%
    filter(n_windows == 3) %>%
    pull(feature_id)
  union_sig <- dat %>%
    group_by(feature_id) %>%
    summarise(any_sig = any(significant, na.rm = TRUE), .groups = "drop") %>%
    filter(any_sig) %>%
    pull(feature_id)
  persistent <- dat %>%
    group_by(feature_id) %>%
    summarise(all_sig = all(significant, na.rm = TRUE), .groups = "drop") %>%
    filter(all_sig) %>%
    pull(feature_id)

  bind_rows(
    dat %>% filter(feature_id %in% all_common) %>% mutate(temporal_analysis_set = "ALL_COMMON_FEATURES"),
    dat %>% filter(feature_id %in% union_sig) %>% mutate(temporal_analysis_set = "UNION_SIGNIFICANT"),
    dat %>% filter(feature_id %in% persistent) %>% mutate(temporal_analysis_set = "PERSISTENT_SIGNALS")
  )
}

standardized_cache_ready <- all(file.exists(standardized_cache_outputs)) && Sys.getenv("TEMPORAL_EFFECTS_REBUILD_STANDARDIZED", "0") != "1"
if (cache_options$reuse_cache && standardized_cache_ready) {
  add_qc("Standardized effect tables loaded from cache; upstream raw files were not reread.")
  copy_cached_standardized_tables()
} else {
  add_qc("Exact exposure windows requested: ", paste(window_map$exposure, collapse = ", "))
  add_qc("EWAS model scale from original script: beta values entered directly into limma.")
  add_qc("PWAS model scale: log2 protein abundance after >10% observed-value QC.")

  exposure_df <- load_exposure_table()
  ref_iqr <- compute_reference_iqr(exposure_df)
  add_qc("Reference IQRs: ", paste(names(ref_iqr), signif(ref_iqr, 4), sep = "=", collapse = "; "))

  ewas_std <- build_standardized_table("EWAS", exposure_df, ref_iqr) %>%
    make_analysis_sets()
  pwas_std <- build_standardized_table("PWAS", exposure_df, ref_iqr) %>%
    make_analysis_sets()

  combined <- bind_rows(
    ewas_std %>% mutate(omics = "EWAS"),
    pwas_std %>% mutate(omics = "PWAS")
  )

  fwrite(ewas_std, standardized_outputs[["EWAS"]])
  fwrite(pwas_std, standardized_outputs[["PWAS"]])
  fwrite(combined, standardized_outputs[["combined"]])

  fwrite(ewas_std, standardized_cache_outputs[["EWAS"]])
  fwrite(pwas_std, standardized_cache_outputs[["PWAS"]])
  fwrite(combined, standardized_cache_outputs[["combined"]])
  add_qc("Standardized effect tables cached to: ", standardized_cache_dir)

  dup_check <- combined %>%
    count(omics, temporal_analysis_set, feature_id, window) %>%
    filter(n > 1)
  add_qc("Duplicate feature-window rows after analysis-set expansion: ", nrow(dup_check))
}

writeLines(qc_lines, file.path(qc_dir, "01_standardization_audit_trail.txt"))