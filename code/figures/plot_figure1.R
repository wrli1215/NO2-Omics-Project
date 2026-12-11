#!/usr/bin/env Rscript
# Purpose: draw a compact, editable study-design schematic.
# Inputs: none (labels are defined below). Output: Figure1_demo.pdf. Figure: 1.

plot_figure1 <- function(output) {
  grDevices::pdf(output, width = 7.2, height = 3.2, useDingbats = FALSE)
  graphics::plot.new(); graphics::plot.window(xlim = c(0, 10), ylim = c(0, 4))
  boxes <- data.frame(x = c(1.3, 4.2, 7.0, 9.0), label = c("NO2 exposure", "EWAS", "PWAS", "Integration"), col = c("#4B5563", "#B55D60", "#5875A4", "#785E84"))
  for (i in seq_len(nrow(boxes))) {
    graphics::rect(boxes$x[i] - 0.85, 1.4, boxes$x[i] + 0.85, 2.6, col = boxes$col[i], border = "#333333")
    graphics::text(boxes$x[i], 2, boxes$label[i], col = "white", cex = 1.1)
    if (i < nrow(boxes)) graphics::arrows(boxes$x[i] + 0.9, 2, boxes$x[i + 1] - 0.9, 2, length = 0.09)
  }
  graphics::text(5, 3.45, "NO2 EWAS + PWAS study workflow", font = 2, cex = 1.25)
  grDevices::dev.off()
}

