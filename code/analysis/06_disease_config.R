#!/usr/bin/env Rscript
# Set approved input and output locations for pathway-to-disease aggregation.

suppressPackageStartupMessages(library(data.table))

input_dir <- Sys.getenv("NO2_OMICS_DISEASE_INPUT_DIR")
output_dir <- Sys.getenv("NO2_OMICS_DISEASE_OUTPUT_DIR", "results/pathway_disease")
if (!nzchar(input_dir)) stop("Set NO2_OMICS_DISEASE_INPUT_DIR to approved pathway and disease annotation tables.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

input_files <- c(
  pathway_membership = "pathway_gene_membership.csv",
  ewas_annotations = "ewas_disease_annotations.csv",
  pwas_annotations = "pwas_disease_annotations.csv"
)

read_input <- function(key) {
  path <- file.path(input_dir, input_files[[key]])
  if (!file.exists(path)) stop("Missing approved input: ", path)
  fread(path)
}

first_col <- function(dt, candidates) {
  hit <- intersect(candidates, names(dt))[1]
  if (is.na(hit)) stop("Required column not found; expected one of: ", paste(candidates, collapse = ", "))
  hit
}

clean_id <- function(x) trimws(as.character(x))
normalize_disease_key <- function(x) {
  x <- tolower(clean_id(x))
  x <- gsub("[[:space:]]+", " ", x)
  gsub("[[:punct:]]+", "", x)
}

reportable_disease_filter <- function(dt, disease_col, category_col) {
  key <- normalize_disease_key(dt[[disease_col]])
  dt[!is.na(get(disease_col)) & get(disease_col) != "" & key != "child abuse" &
       !is.na(get(category_col)) & get(category_col) %in% c("Respiratory", "Cardiovascular", "Immune/inflammatory", "Metabolic", "Neurological", "Aging", "Pregnancy/reproductive") &
       !grepl("cancer|carcinoma|tumou?r|neoplasm|leukemia|lymphoma|melanoma", get(disease_col), ignore.case = TRUE)]
}

write_csv <- function(dt, name) fwrite(as.data.table(dt), file.path(output_dir, name))