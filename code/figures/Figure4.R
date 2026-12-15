#!/usr/bin/env Rscript
# Render Figure 4 temporal standardized-effect panels from approved plotting tables.


suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/")) else normalizePath(getwd(), winslash = "/")
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
data_dir <- Sys.getenv("NO2_OMICS_FIGURE4_DATA_DIR", unset = "")
if (!nzchar(data_dir) || !dir.exists(data_dir)) {
  stop("Set NO2_OMICS_FIGURE4_DATA_DIR to the approved Figure 4 plotting-input directory.", call. = FALSE)
}
panel_dir <- file.path(repo_dir, "results", "Figure04")
combined_dir <- panel_dir
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

window_levels <- c("Short", "Mid", "Long")
window_labels <- c("Short-term", "Mid-term", "Long-term")
window_cols <- c(Short = "#B55D60", Mid = "#5875A4", Long = "#59A14F")
density_cols <- c(EWAS = "#8F2D2D", PWAS = "#E7A3A3")
density_cols_mid <- c(EWAS = "#244C7A", PWAS = "#9CB7D8")
density_cols_long <- c(EWAS = "#2E6B32", PWAS = "#A9D6A5")
pt_size <- function(pt) pt / 2.845276

set_factor_windows <- function(dat) {
  dat[, window := factor(as.character(window), levels = window_levels)]
  dat[, term := factor(as.character(term), levels = window_labels)]
  dat[, omics := factor(as.character(omics), levels = c("EWAS", "PWAS"))]
  dat
}

theme_fig4 <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.title = element_text(size = base_size + 1),
      axis.text = element_text(size = base_size),
      strip.text = element_text(size = base_size + 1, face = "bold"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size),
      legend.position = "bottom",
      plot.title = element_text(size = base_size + 2, face = "bold", hjust = 0.5),
      plot.tag = element_text(size = 11, face = "bold"),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_multi <- function(plot, dir, stem, width, height) {
  for (ext in c("pdf", "png", "svg")) {
    target <- file.path(dir, paste0(stem, ".", ext))
    tryCatch(
      ggsave(
        target, plot,
        width = width, height = height,
        dpi = ifelse(ext == "png", 600, 300),
        device = if (ext == "svg") grDevices::svg else NULL
      ),
      error = function(e) {
        alt <- file.path(dir, paste0(stem, "_updated.", ext))
        warning("Could not write ", target, "; writing ", alt, " instead. Reason: ", conditionMessage(e))
        ggsave(
          alt, plot,
          width = width, height = height,
          dpi = ifelse(ext == "png", 600, 300),
          device = if (ext == "svg") grDevices::svg else NULL
        )
      }
    )
  }
}

pc <- set_factor_windows(fread(file.path(data_dir, "Figure4_PERSISTENT_CONCORDANT_SIGNALS.csv")))
top20_ewas <- set_factor_windows(fread(file.path(data_dir, "Figure4_top20_EWAS_PERSISTENT_CONCORDANT.csv")))
top20_pwas <- set_factor_windows(fread(file.path(data_dir, "Figure4_top20_PWAS_PERSISTENT_CONCORDANT.csv")))
supp <- set_factor_windows(fread(file.path(data_dir, "Figure4_supplement_temporal_distribution_data.csv")))
top_pct <- set_factor_windows(fread(file.path(data_dir, "Figure4_top_percentile_crossomics_density_data.csv")))
summary_set <- set_factor_windows(fread(file.path(data_dir, "Figure4_temporal_summary_by_set.csv")))

plot_box_trajectory <- function(dat, omics_name) {
  d <- dat[omics == omics_name]
  line_alpha <- if (omics_name == "EWAS") 0.055 else 0.16
  line_width <- if (omics_name == "EWAS") 0.15 else 0.20
  ggplot(d, aes(x = window, y = abs_beta_std_within)) +
    geom_line(aes(group = feature_id), color = "grey62", alpha = line_alpha, linewidth = line_width) +
    geom_boxplot(aes(fill = window), width = 0.58, outlier.shape = NA, alpha = 0.70, color = "black", linewidth = 0.32) +
    scale_x_discrete(labels = window_labels) +
    scale_fill_manual(values = window_cols) +
    labs(title = paste0(omics_name, " concordant signals"), x = NULL, y = expression("|"*beta[std]*"|")) +
    theme_fig4() +
    theme(legend.position = "none")
}

plot_top20_forest <- function(dat, omics_name, show_legend = TRUE) {
  dat[, feature_label := factor(as.character(feature_label), levels = unique(as.character(feature_label)))]
  dodge <- position_dodge(width = 0.72)
  ggplot(dat, aes(x = feature_label, y = beta_std_within, color = window)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey45", linewidth = 0.50) +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), position = dodge, width = 0.16, linewidth = 0.78, alpha = 0.92) +
    geom_point(position = dodge, size = 1.9) +
    scale_color_manual(values = window_cols, labels = window_labels) +
    labs(title = paste0("Top 20 ", ifelse(omics_name == "EWAS", "CpGs", "proteins")), x = NULL, y = expression(beta[std]~"(95% CI)")) +
    theme_fig4() +
    theme(
      axis.text.x = element_text(size = 5.7, angle = 45, hjust = 1, vjust = 1),
      legend.position = if (show_legend) "bottom" else "none"
    )
}

plot_median_trajectory <- function(dat, set_name = "PERSISTENT_CONCORDANT_SIGNALS") {
  med <- dat[, .(
    median_abs = median(abs_beta_std_cross, na.rm = TRUE),
    q25 = quantile(abs_beta_std_cross, 0.25, na.rm = TRUE),
    q75 = quantile(abs_beta_std_cross, 0.75, na.rm = TRUE)
  ), by = .(omics, window, term)]
  ggplot(med, aes(x = window, y = median_abs, group = omics, linetype = omics, shape = omics)) +
    geom_line(color = "black", linewidth = 0.75) +
    geom_point(aes(color = window), size = 2) +
    geom_errorbar(aes(ymin = q25, ymax = q75, color = window), width = 0.08, linewidth = 0.62) +
    scale_x_discrete(labels = window_labels) +
    scale_color_manual(values = window_cols, guide = "none") +
    scale_shape_manual(values = c(EWAS = 16, PWAS = 17)) +
    labs(title = "Median trajectory", x = NULL, y = expression("Median |"*beta[std,cross]*"|")) +
    theme_fig4() +
    guides(linetype = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
}

plot_density_window <- function(dat, win, title_text, cols) {
  d <- dat[window == win]
  stats <- d[is.finite(abs_beta_std_within), .(
    median_beta = median(abs_beta_std_within, na.rm = TRUE),
    mean_beta = mean(abs_beta_std_within, na.rm = TRUE),
    density_peak = if (.N > 1 && length(unique(abs_beta_std_within)) > 1) max(density(abs_beta_std_within, adjust = 1.05)$y, na.rm = TRUE) else NA_real_
  ), by = .(omics)]
  stats[, segment_height := density_peak * 1.08]
  median_labels <- copy(stats)
  median_labels[, label := sprintf("%s median = %.3f", omics, median_beta)]
  median_labels[, label_row := ifelse(as.character(omics) == "EWAS", 1.15, 2.05)]
  ggplot(d, aes(x = abs_beta_std_within, fill = omics, color = omics)) +
    geom_density(alpha = 0.34, linewidth = 0.62, adjust = 1.05) +
    geom_segment(data = stats, aes(x = median_beta, xend = median_beta, y = 0, yend = segment_height),
                 inherit.aes = FALSE, color = "black", linewidth = 0.38, linetype = "solid") +
    geom_segment(data = stats, aes(x = mean_beta, xend = mean_beta, y = 0, yend = segment_height),
                 inherit.aes = FALSE, color = "grey45", linewidth = 0.38, linetype = "dashed") +
    geom_label(data = median_labels, aes(x = Inf, y = Inf, label = label, vjust = label_row),
               inherit.aes = FALSE, hjust = 1.03, size = pt_size(6.3), label.size = 0,
               label.padding = grid::unit(0.08, "lines"), fill = scales::alpha("white", 0.72), color = "black", show.legend = FALSE) +
    scale_fill_manual(values = cols) +
    scale_color_manual(values = cols) +
    labs(title = title_text, x = expression("|"*beta[std]*"|"), y = "Density") +
    theme_fig4()
}

plot_supp_set <- function(set_name, title_prefix) {
  d <- supp[temporal_analysis_set == set_name]
  pA <- d[omics == "EWAS"] %>%
    ggplot(aes(x = window, y = abs_beta_std_within, fill = window)) +
    geom_violin(trim = FALSE, alpha = 0.42, linewidth = 0.25) +
    geom_boxplot(width = 0.18, outlier.shape = NA, color = "black", linewidth = 0.25) +
    scale_x_discrete(labels = window_labels) +
    scale_fill_manual(values = window_cols) +
    labs(title = "EWAS", x = NULL, y = expression("|"*beta[std]*"|")) +
    theme_fig4() + theme(legend.position = "none")
  pB <- d[omics == "PWAS"] %>%
    ggplot(aes(x = window, y = abs_beta_std_within, fill = window)) +
    geom_violin(trim = FALSE, alpha = 0.42, linewidth = 0.25) +
    geom_boxplot(width = 0.18, outlier.shape = NA, color = "black", linewidth = 0.25) +
    scale_x_discrete(labels = window_labels) +
    scale_fill_manual(values = window_cols) +
    labs(title = "PWAS", x = NULL, y = expression("|"*beta[std]*"|")) +
    theme_fig4() + theme(legend.position = "none")
  pC <- plot_median_trajectory(d, set_name) + labs(title = "EWAS/PWAS median trajectory")
  (pA | pB | pC) + plot_annotation(title = title_prefix, tag_levels = "A") &
    theme(plot.tag = element_text(size = 11, face = "bold"))
}

plot_hist_one <- function(omics_name) {
  d <- supp[temporal_analysis_set == "PERSISTENT_SIGNALS" & omics == omics_name]
  stats <- d[, .(
    median_beta = median(abs_beta_std_within, na.rm = TRUE),
    mean_beta = mean(abs_beta_std_within, na.rm = TRUE),
    label_x = quantile(abs_beta_std_within, 0.62, na.rm = TRUE)
  ), by = .(window, term)]
  stats[, label := sprintf("Median = %.3f\nMean = %.3f", median_beta, mean_beta)]
  ggplot(d, aes(x = abs_beta_std_within)) +
    geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "#9AAED0", color = "black", linewidth = 0.22, alpha = 0.82) +
    geom_density(color = "#C86F72", linewidth = 1.05) +
    geom_vline(data = stats, aes(xintercept = median_beta), color = "black", linetype = "dashed", linewidth = 0.70) +
    geom_vline(data = stats, aes(xintercept = mean_beta), color = "#B55D60", linetype = "dashed", linewidth = 0.82) +
    geom_text(data = stats, aes(x = label_x, y = Inf, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = 1.18, size = 2.15, lineheight = 0.88, color = "grey15") +
    facet_wrap(~term, nrow = 1, scales = "free") +
    labs(title = paste0(omics_name, " persistent signals"), x = expression("|"*beta[std]*"|"), y = "Density") +
    theme_fig4() +
    theme(legend.position = "none")
}

plot_top_percentile_density <- function() {
  top_pct[, top_percentile := factor(top_percentile, levels = c("Top 1%", "Top 5%", "Top 10%"))]
  top_pct[, window_label := factor(as.character(window), levels = window_levels, labels = c("Short", "Mid", "Long"))]
  top_pct[, density_group := factor(paste(omics, window_label, sep = " | "))]
  cols <- c("EWAS | Short" = "#8F2D2D", "PWAS | Short" = "#E7A3A3", "EWAS | Mid" = "#244C7A", "PWAS | Mid" = "#9CB7D8", "EWAS | Long" = "#2E6B32", "PWAS | Long" = "#A9D6A5")
  stats <- top_pct[, .(
    median_beta = median(abs_beta_std_cross, na.rm = TRUE),
    mean_beta = mean(abs_beta_std_cross, na.rm = TRUE)
  ), by = .(top_percentile, window_label, density_group, omics)]
  density_peaks <- top_pct[is.finite(abs_beta_std_cross), {
    x <- abs_beta_std_cross
    peak <- if (length(unique(x)) > 1) max(density(x, adjust = 1.05)$y, na.rm = TRUE) else NA_real_
    .(density_peak = peak)
  }, by = .(top_percentile, window_label, density_group, omics)]
  stats <- merge(stats, density_peaks, by = c("top_percentile", "window_label", "density_group", "omics"), all.x = TRUE)
  stats[, segment_height := density_peak * 1.08]
  median_labels <- copy(stats)
  median_labels[, label := sprintf("%s median = %.3f", omics, median_beta)]
  median_labels[, label_row := ifelse(as.character(omics) == "EWAS", 1.15, 2.05)]
  ggplot(top_pct, aes(x = abs_beta_std_cross, fill = density_group, color = density_group)) +
    geom_density(alpha = 0.34, linewidth = 0.68, adjust = 1.05) +
    geom_segment(data = stats, aes(x = median_beta, xend = median_beta, y = 0, yend = segment_height),
                 inherit.aes = FALSE, color = "black", linewidth = 0.45, linetype = "solid") +
    geom_segment(data = stats, aes(x = mean_beta, xend = mean_beta, y = 0, yend = segment_height),
                 inherit.aes = FALSE, color = "grey45", linewidth = 0.45, linetype = "dashed") +
    geom_label(data = median_labels, aes(x = Inf, y = Inf, label = label, vjust = label_row),
               inherit.aes = FALSE, hjust = 1.02, size = pt_size(8), label.size = 0,
               label.padding = grid::unit(0.09, "lines"), fill = scales::alpha("white", 0.72), color = "black", show.legend = FALSE) +
    facet_grid(top_percentile ~ window_label, scales = "free") +
    scale_fill_manual(values = cols, drop = FALSE) +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(title = "Top percentile cross-omics comparison", x = expression("|"*beta[std,cross]*"|"), y = "Density") +
    theme_fig4() +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE), color = guide_legend(nrow = 1, byrow = TRUE))
}

plot_temporal_count_summary <- function() {
  d <- unique(summary_set[, .(temporal_analysis_set, omics, window, term, n_features)])
  d[, temporal_analysis_set := factor(as.character(temporal_analysis_set),
    levels = c("ALL_COMMON_FEATURES", "UNION_SIGNIFICANT", "PERSISTENT_SIGNALS", "PERSISTENT_CONCORDANT_SIGNALS"))]
  d[, count_label := format(n_features, big.mark = ",", scientific = FALSE)]
  ggplot(d, aes(x = temporal_analysis_set, y = n_features, fill = window)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62, color = "black", linewidth = 0.15, alpha = 0.86) +
    geom_text(aes(label = count_label), position = position_dodge(width = 0.72), angle = 90,
              hjust = -0.05, size = pt_size(7), color = "grey20") +
    facet_wrap(~omics, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = window_cols, labels = window_labels) +
    scale_y_log10(expand = expansion(mult = c(0.02, 0.24))) +
    labs(title = "Temporal analysis set sizes", x = NULL, y = "Number of features (log10 scale)") +
    theme_fig4(base_size = 9) +
    theme(
      axis.title = element_text(size = 6),
      axis.text = element_text(size = 6),
      axis.text.x = element_text(angle = 35, hjust = 1, size = 6),
      strip.text = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 9),
      plot.title = element_text(size = 9, face = "bold", hjust = 0.5)
    )
}
pA <- plot_box_trajectory(pc, "EWAS")
pB <- plot_top20_forest(top20_ewas, "EWAS", show_legend = FALSE)
pC <- plot_box_trajectory(pc, "PWAS")
pD <- plot_top20_forest(top20_pwas, "PWAS", show_legend = TRUE)
pE <- plot_median_trajectory(pc)
pF <- plot_density_window(pc, "Short", "Short-term", density_cols)
pG <- plot_density_window(pc, "Mid", "Mid-term", density_cols_mid)
pH <- plot_density_window(pc, "Long", "Long-term", density_cols_long)

panel_objects <- list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF, G = pG, H = pH)
for (nm in names(panel_objects)) {
  save_multi(panel_objects[[nm]], panel_dir, paste0("Figure4", nm), 3.8, 3.2)
}
row1 <- (pA | pB) + plot_layout(widths = c(1, 2))
row2 <- (pC | pD) + plot_layout(widths = c(1, 2))
row3 <- (pE | pF | pG | pH) + plot_layout(widths = c(1, 1, 1, 1))
figure4 <- (row1 / row2 / row3) +
  plot_layout(heights = c(1.08, 1.08, 0.98)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))
save_multi(figure4, combined_dir, "Figure4_main", 8.27, 8.9)
supp1 <- plot_supp_set("ALL_COMMON_FEATURES", "ALL_COMMON_FEATURES")
save_multi(supp1, combined_dir, "Supplementary_Figure4_1_ALL_COMMON_FEATURES", 9.0, 3.4)

supp2 <- plot_supp_set("UNION_SIGNIFICANT", "UNION_SIGNIFICANT")
save_multi(supp2, combined_dir, "Supplementary_Figure4_2_UNION_SIGNIFICANT", 9.0, 3.4)

supp3 <- plot_hist_one("EWAS")
save_multi(supp3, combined_dir, "Supplementary_Figure4_3_EWAS_persistent_beta_distribution", 8.4, 3.2)

supp4 <- plot_hist_one("PWAS")
save_multi(supp4, combined_dir, "Supplementary_Figure4_4_PWAS_persistent_beta_distribution", 8.4, 3.2)

supp5 <- plot_top_percentile_density()
save_multi(supp5, combined_dir, "Supplementary_Figure4_5_top_percentile_crossomics_density", 9.4, 7.2)

supp6 <- plot_temporal_count_summary()
save_multi(supp6, combined_dir, "Supplementary_Figure4_6_temporal_summary_counts", 8.8, 4.2)

message("Figure4 plotting complete.")
