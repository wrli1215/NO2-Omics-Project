#!/usr/bin/env Rscript
# Purpose: summarise concordance between gene-mapped EWAS and PWAS signals.
# Inputs: a gene-level table with EWAS and PWAS effect estimates. Outputs: concordance metrics.
# Figure: 6.

summarise_crossomics_convergence <- function(tab) {
  stopifnot(all(c("gene", "ewas_beta", "pwas_beta") %in% names(tab)))
  data.frame(
    n_genes = nrow(tab),
    n_same_direction = sum(sign(tab$ewas_beta) == sign(tab$pwas_beta)),
    pearson_r = stats::cor(tab$ewas_beta, tab$pwas_beta),
    stringsAsFactors = FALSE
  )
}

