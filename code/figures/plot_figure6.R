#!/usr/bin/env Rscript
# Purpose: visualise gene-level convergence between EWAS and PWAS effect estimates.
# Inputs: crossomics_demo.csv. Output: Figure6_demo.pdf. Figure: 6.

plot_figure6 <- function(input_csv, output) {
  x <- read.csv(input_csv)
  grDevices::pdf(output, width = 5.2, height = 4.2, useDingbats = FALSE)
  graphics::plot(x$ewas_beta, x$pwas_beta, pch = 21, bg = ifelse(x$shared, "#785E84", "#D9D9D9"), col = "white",
    xlab = "EWAS effect estimate", ylab = "PWAS effect estimate", main = "Cross-omics convergence")
  graphics::abline(h = 0, v = 0, lty = 3, col = "grey60")
  grDevices::dev.off()
}

