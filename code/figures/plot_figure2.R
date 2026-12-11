#!/usr/bin/env Rscript
# Purpose: plot an EWAS volcano plot from a feature-level association result table.
# Inputs: ewas_associations_demo.csv. Output: Figure2_demo.pdf. Figure: 2.

plot_figure2 <- function(results_csv, output) {
  x <- read.csv(results_csv)
  grDevices::pdf(output, width = 5.2, height = 4.2, useDingbats = FALSE)
  graphics::plot(x$beta, -log10(pmax(x$p_value, 1e-300)), pch = 21, bg = "#B55D60", col = "white",
    xlab = "EWAS effect estimate", ylab = expression(-log[10](P)), main = "EWAS associations")
  graphics::abline(h = -log10(0.05 / nrow(x)), lty = 2, col = "grey40")
  grDevices::dev.off()
}

