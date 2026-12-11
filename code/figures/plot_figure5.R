#!/usr/bin/env Rscript
# Purpose: plot frozen enrichment terms with bars proportional to -log10 raw P values.
# Inputs: enrichment term table. Output: Figure5_demo.pdf. Figure: 5.

plot_figure5 <- function(enrichment, output) {
  enrichment <- enrichment[order(enrichment$minus_log10_raw_p), ]
  grDevices::pdf(output, width = 6.2, height = 4.0, useDingbats = FALSE)
  graphics::par(mar = c(4, 9, 2, 1))
  graphics::barplot(enrichment$minus_log10_raw_p, names.arg = enrichment$term, horiz = TRUE, las = 1,
    col = "#785E84", xlab = expression(-log[10](raw~P)), main = "Functional enrichment")
  grDevices::dev.off()
}

