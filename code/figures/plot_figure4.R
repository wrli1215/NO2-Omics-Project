#!/usr/bin/env Rscript
# Purpose: illustrate short-, mid-, and long-term effect trajectories.
# Inputs: temporal summary table. Output: Figure4_demo.pdf. Figure: 4.

plot_figure4 <- function(temporal, output) {
  grDevices::pdf(output, width = 5.2, height = 4.1, useDingbats = FALSE)
  graphics::matplot(seq_along(levels(temporal$window)), tapply(temporal$beta, list(temporal$feature, temporal$window), mean), type = "b", pch = 16,
    xaxt = "n", xlab = "Exposure window", ylab = "Effect estimate", main = "Temporal association patterns")
  graphics::axis(1, at = seq_along(levels(temporal$window)), labels = levels(temporal$window))
  grDevices::dev.off()
}

