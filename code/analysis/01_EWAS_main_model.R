#!/usr/bin/env Rscript
# Fit PM2.5-adjusted EWAS limma models for the three NO2 exposure windows.


suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

data_dir <- Sys.getenv("NO2_OMICS_CONTROLLED_DATA")
output_dir <- Sys.getenv("NO2_OMICS_OUTPUT_DIR", "results/EWAS")
if (!nzchar(data_dir)) stop("Set NO2_OMICS_CONTROLLED_DATA to the approved controlled-data directory.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

methylation_file <- file.path(data_dir, "methy_3523.rdata")
trait_file <- file.path(data_dir, "trait.Rdata")
exposure_file <- file.path(data_dir, "data_df_no2_new.RData")
if (!all(file.exists(c(methylation_file, trait_file, exposure_file)))) {
  stop("Missing controlled EWAS input(s).")
}

window_spec <- data.table(
  window = c("short", "mid", "long"),
  label = c("Short-term (1 month)", "Mid-term (12 months)", "Long-term (10 years)"),
  no2 = c("no2_0m", "no2_0y", "no2_10y"),
  pm25_default = c("pm25_0m", "pm25_0y", "pm25_10y")
)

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

methylation_object <- Sys.getenv("NO2_OMICS_METHYLATION_OBJECT", "methy_3523")
beta <- load_rdata_object(methylation_file, methylation_object, is.matrix)
trait <- as.data.frame(load_rdata_object(
  trait_file,
  Sys.getenv("NO2_OMICS_TRAIT_OBJECT", ""),
  function(x) is.data.frame(x) || is.data.table(x)
), check.names = FALSE)
exposure <- as.data.frame(load_rdata_object(
  exposure_file,
  Sys.getenv("NO2_OMICS_EXPOSURE_OBJECT", ""),
  function(x) (is.data.frame(x) || is.data.table(x)) && all(c("no2_0m", "no2_0y", "no2_10y") %in% names(x))
), check.names = FALSE)

id_trait <- intersect(c("IID", "ID", "eid", "sample_id"), names(trait))[1]
id_exposure <- intersect(c("IID", "ID", "eid", "sample_id"), names(exposure))[1]
if (is.na(id_trait) || is.na(id_exposure)) stop("Trait and exposure tables must each contain a sample-ID column.")
names(trait)[names(trait) == id_trait] <- "IID"
names(exposure)[names(exposure) == id_exposure] <- "IID"
trait <- merge(trait, exposure, by = "IID", all.x = TRUE)

resolve_pm25 <- function(row, trait_table) {
  key <- toupper(row$window)
  supplied <- Sys.getenv(paste0("NO2_OMICS_PM25_", key), unset = "")
  candidates <- unique(c(supplied, row$pm25_default, sub("^pm25", "pm2.5", row$pm25_default), sub("^pm25", "PM25", row$pm25_default), sub("^pm25", "PM2.5", row$pm25_default)))
  hit <- intersect(candidates[nzchar(candidates)], names(trait_table))
  if (!length(hit)) stop("No corresponding-window PM2.5 variable found for ", row$no2, ".")
  hit[[1]]
}

required_base <- c("IID", "Age", "Sex", "Smoker", "smoke_pack_year", "Batch", "Region", "BMI", "B", "NK", "CD4T", "CD8T", "Mono", paste0("SNPPC", 1:10))
missing_base <- setdiff(required_base, names(trait))
if (length(missing_base)) stop("Missing EWAS covariate(s): ", paste(missing_base, collapse = ", "))
trait[c("Sex", "Smoker", "Batch", "Region")] <- lapply(trait[c("Sex", "Smoker", "Batch", "Region")], as.factor)
numeric_fields <- setdiff(required_base, c("IID", "Sex", "Smoker", "Batch", "Region"))
trait[numeric_fields] <- lapply(trait[numeric_fields], as.numeric)

paired_file <- file.path(data_dir, "paired_analysis_sample_ids.csv")
if (!file.exists(paired_file)) stop("Missing paired analysis ID file: ", paired_file)
paired <- fread(paired_file, data.table = FALSE)
if (!identical(names(paired), "IID") || anyDuplicated(paired$IID) || anyNA(paired$IID)) {
  stop("paired_analysis_sample_ids.csv must contain one unique, non-missing IID column.")
}
paired_ids <- as.character(paired$IID)
missing_ids <- c(setdiff(paired_ids, colnames(beta)), setdiff(paired_ids, trait$IID), setdiff(paired_ids, exposure$IID))
if (length(missing_ids)) stop("Paired IDs must be present in methylation, trait and exposure inputs.")
beta <- beta[, paired_ids, drop = FALSE]
trait <- trait[match(paired_ids, trait$IID), , drop = FALSE]
if (!identical(as.character(trait$IID), paired_ids)) stop("Paired EWAS sample IDs could not be aligned.")
if (nrow(trait) != 2587L) message("Paired EWAS cohort contains ", nrow(trait), " participants; the formal cohort is 2587.")
message("Paired EWAS cohort: ", nrow(trait), " participants.")
annotation <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
annotation_sub <- annotation[match(rownames(beta), annotation$Name), c(1, 2)]

for (i in seq_len(nrow(window_spec))) {
  row <- window_spec[i]
  pm25 <- resolve_pm25(row, trait)
  keep <- c(required_base, row$no2, pm25)
  missing <- setdiff(keep, names(trait))
  if (length(missing)) stop("Missing primary-model variable(s): ", paste(missing, collapse = ", "))
  model_data <- trait[, keep, drop = FALSE]
  if (anyNA(model_data)) stop("Missing primary-model values for ", row$window, "; no covariate values are silently dropped.")
  assay <- beta[, model_data$IID, drop = FALSE]
  message(row$window, " EWAS analysis n = ", nrow(model_data))
  design <- model.matrix(as.formula(paste("~ 0 +", paste(c(row$no2, pm25, required_base[-1]), collapse = " + "))), data = model_data)
  fit <- eBayes(lmFit(assay, design))
  result <- topTable(fit, num = Inf, coef = row$no2, genelist = annotation_sub, adjust.method = "BH")
  result$IID <- rownames(result)
  result$window <- row$window
  result$pm25_adjustment <- pm25
  result$significant <- is.finite(result$P.Value) & result$P.Value < 5e-8
  fwrite(as.data.table(result), file.path(output_dir, paste0(row$no2, ".txt")), sep = " ")
}

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))