#!/usr/bin/env Rscript
# Purpose: calculate over-representation p values and BH-adjusted FDR for predefined gene sets.
# Inputs: overlap counts and gene-set/background sizes. Outputs: enrichment evidence table.
# Figure: 5. The final displayed terms are supplied as frozen plotting tables, not re-selected here.

run_overrepresentation <- function(terms, query_size) {
  required <- c("term", "overlap", "set_size", "background_size")
  stopifnot(all(required %in% names(terms)))
  terms$raw_p <- with(terms, stats::phyper(overlap - 1, set_size, background_size - set_size, query_size, lower.tail = FALSE))
  terms$fdr <- stats::p.adjust(terms$raw_p, method = "BH")
  terms$minus_log10_raw_p <- -log10(pmax(terms$raw_p, .Machine$double.xmin))
  terms[order(terms$raw_p), ]
}

