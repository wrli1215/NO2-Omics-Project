#!/usr/bin/env Rscript
# Purpose: plot a PWAS volcano plot from a protein-level association result table.
# Inputs: pwas_associations_demo.csv. Output: Figure3_demo.pdf. Figure: 3.

plot_figure3 <- function(results_csv, output) {
  x <- read.csv(results_csv)
  grDevices::pdf(output, width = 5.2, height = 4.2, useDingbats = FALSE)
  graphics::plot(x$beta, -log10(pmax(x$p_value, 1e-300)), pch = 21, bg = "#5875A4", col = "white",
    xlab = "PWAS effect estimate", ylab = expression(-log[10](P)), main = "PWAS associations")
  graphics::abline(h = -log10(0.05 / nrow(x)), lty = 2, col = "grey40")
  grDevices::dev.off()
}

