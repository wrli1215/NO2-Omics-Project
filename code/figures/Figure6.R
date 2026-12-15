#!/usr/bin/env Rscript
# Render the Figure 6 observed-versus-expected co-membership panel.


suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_dir <- Sys.getenv("NO2_OMICS_FIGURE_DATA_DIR")
output_dir <- Sys.getenv("NO2_OMICS_FIGURE_OUTPUT_DIR", "results/Figure06")
if (!nzchar(input_dir)) stop("Set NO2_OMICS_FIGURE_DATA_DIR to a directory containing observed_expected_functional_comembership.csv.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
input_file <- file.path(input_dir, "observed_expected_functional_comembership.csv")
if (!file.exists(input_file)) stop("Missing Figure 6E plotting input: ", input_file)

dt <- fread(input_file)
needed <- c("background", "database", "metric", "fold_change", "bootstrap_CI_low", "bootstrap_CI_high", "FDR_BH")
if (length(setdiff(needed, names(dt)))) stop("Figure 6E input is missing required columns.")
dt[, database := factor(database, levels = rev(c("Combined", "GO", "KEGG", "Reactome")))]
dt[, metric := factor(metric, levels = c("unique_pairs", "pair_term_records"), labels = c("Unique pair", "Pair-term record"))]
dt[, background := factor(background, levels = c("ASSAY_SPECIFIC", "HUMAN_ALL"), labels = c("Assay-specific", "All pathway genes"))]
dt[, significance := fifelse(FDR_BH < 0.05, "*", "")]
x_max <- max(dt$bootstrap_CI_high, dt$fold_change, na.rm = TRUE)

p <- ggplot(dt, aes(x = fold_change, y = database, shape = metric, fill = background)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_errorbarh(aes(xmin = bootstrap_CI_low, xmax = bootstrap_CI_high), position = position_dodge(width = 0.60), height = 0, linewidth = 0.50, colour = "grey25") +
  geom_point(position = position_dodge(width = 0.60), size = 2.2, colour = "grey15", stroke = 0.35) +
  geom_text(aes(label = significance, x = pmin(bootstrap_CI_high + x_max * 0.035, x_max * 1.06)), position = position_dodge(width = 0.60), hjust = 0, size = 3) +
  scale_shape_manual(values = c("Unique pair" = 22, "Pair-term record" = 23), name = "Metric") +
  scale_fill_manual(values = c("Assay-specific" = "#785E84", "All pathway genes" = "#D7CCD9"), name = "Background") +
  coord_cartesian(xlim = c(0, x_max * 1.12), clip = "off") +
  labs(x = "Observed/expected", y = NULL) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(legend.position = "top", plot.margin = margin(4, 20, 4, 4))

ggsave(file.path(output_dir, "Figure6E_observed_expected.pdf"), p, width = 3.3, height = 3.1, device = cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "Figure6E_observed_expected.png"), p, width = 3.3, height = 3.1, dpi = 600, bg = "white")