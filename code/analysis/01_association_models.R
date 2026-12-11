#!/usr/bin/env Rscript
# Purpose: fit the manuscript's limma-style EWAS/PWAS association models on supplied matrices.
# Inputs: participant metadata and feature matrix CSVs. Outputs: feature-level association tables.
# Figures: 2 (EWAS), 3 (PWAS), and temporal summaries used in Figure 4.

fit_association_model <- function(metadata_csv, feature_csv, exposure = "no2_short") {
  if (!requireNamespace("limma", quietly = TRUE)) stop("Install Bioconductor package 'limma' before running this script.")
  meta <- read.csv(metadata_csv, check.names = FALSE)
  features <- read.csv(feature_csv, check.names = FALSE)
  dat <- merge(meta, features, by = "participant_id", sort = FALSE)
  feature_names <- setdiff(names(features), "participant_id")
  design <- model.matrix(stats::as.formula(paste("~", exposure, "+ age + sex")), data = dat)
  fit <- limma::eBayes(limma::lmFit(t(as.matrix(dat[, feature_names, drop = FALSE])), design))
  coef_name <- exposure
  tt <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  se <- fit$stdev.unscaled[, coef_name] * sqrt(fit$s2.post)
  data.frame(feature = rownames(tt), beta = tt$logFC, se = se[rownames(tt)], p_value = tt$P.Value,
             fdr = stats::p.adjust(tt$P.Value, method = "BH"), row.names = NULL)
}

run_demo_associations <- function(root) {
  demo <- file.path(root, "data", "demo")
  out <- file.path(root, "results", "demo")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ewas <- fit_association_model(file.path(demo, "participant_metadata_demo.csv"), file.path(demo, "methylation_demo.csv"))
  pwas <- fit_association_model(file.path(demo, "participant_metadata_demo.csv"), file.path(demo, "protein_demo.csv"))
  write.csv(ewas, file.path(out, "ewas_associations_demo.csv"), row.names = FALSE)
  write.csv(pwas, file.path(out, "pwas_associations_demo.csv"), row.names = FALSE)
  invisible(list(ewas = ewas, pwas = pwas))
}

