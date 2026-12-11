#!/usr/bin/env Rscript
# Purpose: harmonise short-, mid-, and long-term association tables for temporal-pattern plots.
# Inputs: association result tables with feature, beta, p_value, fdr, and window columns.
# Outputs: one ordered feature-by-window summary table. Figure: 4.

summarise_temporal_patterns <- function(result_tables, windows = c("Short", "Mid", "Long")) {
  required <- c("feature", "beta", "p_value", "fdr", "window")
  stopifnot(all(vapply(result_tables, function(x) all(required %in% names(x)), logical(1))))
  out <- do.call(rbind, result_tables)
  out$window <- factor(out$window, levels = windows)
  out[order(out$feature, out$window), required]
}

