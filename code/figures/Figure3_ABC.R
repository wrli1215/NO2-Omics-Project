#!/usr/bin/env Rscript
# Render Figure 3 PWAS and validation panels from approved result tables.

suppressPackageStartupMessages({
  library(cowplot)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(grid)
  library(scales)
  library(tidyr)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

SCRIPT_DIR <- get_script_dir()
REPO <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), winslash = "/", mustWork = TRUE)
DATA <- Sys.getenv("NO2_OMICS_FIGURE3_DATA_DIR", unset = "")
if (!nzchar(DATA) || !dir.exists(DATA)) stop("Set NO2_OMICS_FIGURE3_DATA_DIR to the approved Figure 3 plotting-input directory.")
RESULTS <- file.path(REPO, "results", "Figure03")
PANELS <- file.path(RESULTS, "panels")
COMBINED <- file.path(RESULTS, "combined")
dir.create(PANELS, recursive = TRUE, showWarnings = FALSE)
dir.create(COMBINED, recursive = TRUE, showWarnings = FALSE)

SHORT <- "#B55D60"
MID <- "#5875A4"
LONG <- "#59A14F"
OPPOSITE <- "#D2D6DC"
BLUE <- "#4E79A7"
CHECK_MARK <- intToUtf8(0x221A)

WINDOWS <- tibble::tribble(
  ~window_key, ~window_label, ~window_short, ~file, ~color,
  "short", "Short-term", "Short", "no2_0m_Basic+PM2.5.csv", SHORT,
  "mid", "Mid-term", "Mid", "no2_0y_Basic+PM2.5.csv", MID,
  "long", "Long-term", "Long", "no2_10y_Basic+PM2.5.csv", LONG
)

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
}
as_numeric_safe <- function(x) suppressWarnings(as.numeric(x))
p_evidence <- function(p) -log10(pmax(as_numeric_safe(p), 1e-300))
pip_evidence <- function(pip) {
  pip <- pmin(as_numeric_safe(pip), 0.999999)
  -log10(pmax((1 - pip) / 2, 1e-12))
}

theme_small <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(color = "#20242A"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, color = "#20242A"),
      axis.line = element_line(linewidth = 0.28, color = "#333333"),
      axis.ticks = element_line(linewidth = 0.25, color = "#333333"),
      panel.grid.major = element_line(linewidth = 0.18, color = "#ECEFF3"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = base_size, face = "bold", hjust = 0),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.3),
      plot.margin = margin(2, 2, 2, 2)
    )
}

read_discovery <- function(file) {
  fread(file.path(DATA, file)) %>%
    mutate(
      protein_id = toupper(trimws(as.character(IID))),
      discovery_beta = as_numeric_safe(logFC),
      discovery_p = as_numeric_safe(P.Value),
      discovery_fdr = as_numeric_safe(adj.P.Val)
    )
}

volcano_plot <- function(file, title, show_y = TRUE, legend = FALSE) {
  dat <- fread(file.path(DATA, file)) %>% as.data.frame()
  dat$log2FC <- dat$logFC
  dat$log10P <- -log10(dat$P.Value)
  dat$Sig <- ifelse(
    dat$adj.P.Val < 0.05 & abs(dat$log2FC) >= 0.01,
    ifelse(dat$log2FC > 0.01, "Up-regulated", "Down-regulated"),
    "Not-significant"
  )
  dat$Sig <- factor(dat$Sig, levels = c("Up-regulated", "Down-regulated", "Not-significant"))
  x_limit <- max(0.1, max(abs(dat$log2FC), na.rm = TRUE))
  closest_idx <- which.min(abs(dat$adj.P.Val - 0.05))
  threshold_pvalue <- dat$P.Value[closest_idx]
  label_dat <- dat %>%
    filter(adj.P.Val < 0.05, abs(log2FC) >= 0.01) %>%
    arrange(adj.P.Val, desc(abs(log2FC))) %>%
    slice_head(n = 10)
  ggplot(dat, aes(x = log2FC, y = log10P, colour = Sig)) +
    geom_point(alpha = 0.95, size = 0.85) +
    geom_vline(xintercept = c(-0.01, 0.01), linetype = 2, color = "gray50", linewidth = 0.35) +
    geom_hline(yintercept = -log10(threshold_pvalue), linetype = 2, color = "gray50", linewidth = 0.35) +
    geom_text_repel(
      data = label_dat,
      aes(label = IID),
      size = 1.95,
      max.overlaps = Inf,
      min.segment.length = 0,
      segment.color = NA,
      box.padding = 0.15,
      point.padding = 0.08,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c("Up-regulated" = SHORT, "Down-regulated" = MID, "Not-significant" = "#D2DAE2")) +
    coord_cartesian(xlim = c(-x_limit, x_limit)) +
    labs(title = title, x = NULL, y = if (show_y) expression(-log[10](italic(p))) else NULL) +
    theme_bw(base_size = 7) +
    theme(
      plot.title = element_text(size = 7, face = "bold"),
      axis.text = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      panel.grid = element_blank(),
      legend.position = if (legend) "bottom" else "none",
      legend.title = element_blank(),
      legend.text = element_text(size = 7),
      legend.key.height = unit(0.22, "cm"),
      legend.key.width = unit(0.35, "cm"),
      plot.margin = margin(2, 3, 2, 2)
    )
}

volcano_with_legend <- volcano_plot("no2_0m_Basic+PM2.5.csv", "Short-term", TRUE, TRUE)
volcano_legend <- get_legend(volcano_with_legend)
volcano_row <- plot_grid(
  volcano_plot("no2_0m_Basic+PM2.5.csv", "Short-term", TRUE, FALSE),
  volcano_plot("no2_0y_Basic+PM2.5.csv", "Mid-term", FALSE, FALSE),
  volcano_plot("no2_10y_Basic+PM2.5.csv", "Long-term", FALSE, FALSE),
  nrow = 1,
  labels = c("A", "B", "C"),
  label_size = 11,
  label_fontface = "bold",
  rel_widths = c(1.05, 1, 1)
)
volcano_block <- plot_grid(
  volcano_row,
  ggdraw() + draw_label("Effect size", size = 7),
  volcano_legend,
  ncol = 1,
  rel_heights = c(1, 0.045, 0.095)
)

fmt_pct <- function(x) percent(x, accuracy = 0.1)

pooled_summary <- function(detail, cohort_key) {
  matched <- detail %>% filter(present)
  n_matched <- nrow(matched)
  tibble(
    cohort_key = cohort_key,
    n_matched = n_matched,
    n_direction_consistent = sum(matched$direction_consistent),
    direction_rate = ifelse(n_matched > 0, sum(matched$direction_consistent) / n_matched, NA_real_),
    n_supported = sum(matched$validation_supported),
    support_rate = ifelse(n_matched > 0, sum(matched$validation_supported) / n_matched, NA_real_)
  )
}

pooled_plot <- function(detail, summary, y_label, support_label, legend = FALSE) {
  matched <- detail %>%
    filter(present) %>%
    mutate(
      window_label = factor(recode(window_key, short = "Short-term", mid = "Mid-term", long = "Long-term"),
        levels = c("Short-term", "Mid-term", "Long-term")
      ),
      color_label = if_else(direction_consistent, as.character(window_label), "Opposite direction")
    )
  x_rng <- range(matched$discovery_beta, na.rm = TRUE)
  y_rng <- range(matched$external_beta, na.rm = TRUE)
  x_pad <- diff(x_rng) * 0.10
  y_pad <- diff(y_rng) * 0.10
  if (!is.finite(x_pad) || x_pad == 0) x_pad <- 0.01
  if (!is.finite(y_pad) || y_pad == 0) y_pad <- 0.01
  x_rng <- x_rng + c(-x_pad, x_pad)
  y_rng <- y_rng + c(-y_pad, y_pad)
  stat_label <- paste0(
    "N = ", summary$n_matched, "\n",
    "Same dir. = ", summary$n_direction_consistent, "/", summary$n_matched,
    " (", fmt_pct(summary$direction_rate), ")\n",
    support_label, " = ", summary$n_supported, "/", summary$n_matched,
    " (", fmt_pct(summary$support_rate), ")"
  )
  ggplot(matched, aes(discovery_beta, external_beta)) +
    geom_hline(yintercept = 0, color = "#777777", linewidth = 0.2, linetype = "dashed") +
    geom_vline(xintercept = 0, color = "#777777", linewidth = 0.2, linetype = "dashed") +
    geom_point(aes(color = color_label), alpha = 0.84, size = 1.35) +
    annotate("label", x = x_rng[1], y = y_rng[2], label = stat_label, hjust = 0, vjust = 1,
      size = 1.70, label.size = 0, fill = "#F4F6F8", color = "#20242A", lineheight = 0.92
    ) +
    scale_color_manual(
      values = c("Opposite direction" = OPPOSITE, "Short-term" = SHORT, "Mid-term" = MID, "Long-term" = LONG),
      breaks = c("Short-term", "Mid-term", "Long-term", "Opposite direction")
    ) +
    scale_x_continuous(limits = x_rng, breaks = breaks_pretty(n = 4)) +
    scale_y_continuous(limits = y_rng, breaks = breaks_pretty(n = 4)) +
    labs(x = "NSPT PWAS beta", y = y_label) +
    guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1), nrow = 1)) +
    theme_small() +
    theme(
      legend.position = if (legend) "bottom" else "none",
      legend.key.width = unit(0.35, "cm"),
      legend.key.height = unit(0.22, "cm")
    )
}
ukb_detail <- fread(file.path(DATA, "Figure3_UKB_BasicCovar_validation_detail.csv")) %>%
  transmute(
    window_key, protein_id,
    discovery_beta = as_numeric_safe(discovery_beta),
    external_beta = as_numeric_safe(ukb_beta),
    present = as_logical_safe(ukb_present),
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(successfully_validated)
  )
gs_detail <- fread(file.path(DATA, "Figure3_GenerationScotland_validation_detail.csv")) %>%
  transmute(
    window_key, protein_id,
    discovery_beta = as_numeric_safe(discovery_beta),
    external_beta = as_numeric_safe(gs_beta),
    present = as_logical_safe(gs_present),
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(pip_supported_same_direction)
  )
cardia_sd04_detail <- fread(file.path(DATA, "Figure3_CARDIA_validation_detail.csv")) %>%
  filter(cardia_key == "CARDIA_SD04_validation") %>%
  transmute(
    window_key, protein_id,
    discovery_beta = as_numeric_safe(discovery_beta),
    external_beta = as_numeric_safe(cardia_beta),
    present = as_logical_safe(cardia_present),
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(successfully_validated)
  )

d_plot_legend <- pooled_plot(ukb_detail, pooled_summary(ukb_detail, "UKB"), "UKB cohort beta", "Validated", TRUE)
beta_legend <- get_legend(d_plot_legend)
d_plot <- pooled_plot(ukb_detail, pooled_summary(ukb_detail, "UKB"), "UKB cohort beta", "Validated", FALSE)
e_plot <- pooled_plot(gs_detail, pooled_summary(gs_detail, "GS"), "GS cohort beta", "PIP-supported", FALSE)
f_plot <- pooled_plot(cardia_sd04_detail, pooled_summary(cardia_sd04_detail, "CARDIA"), "CARDIA cohort beta", "Validated", FALSE)
beta_row <- plot_grid(d_plot, e_plot, f_plot, nrow = 1, labels = c("D", "E", "F"), label_size = 11, label_fontface = "bold", rel_widths = c(1, 1, 1), align = "hv", axis = "tblr")
beta_block <- plot_grid(beta_row, beta_legend, ncol = 1, rel_heights = c(1, 0.075))

read_discovery_sig <- function(file, window_key, window_label, window_short) {
  fread(file.path(DATA, file)) %>%
    mutate(
      window_key = window_key,
      window_label = window_label,
      window_short = window_short,
      protein_id = toupper(trimws(as.character(IID))),
      discovery_effect = as_numeric_safe(logFC),
      discovery_p = as_numeric_safe(P.Value),
      discovery_fdr = as_numeric_safe(adj.P.Val)
    ) %>%
    filter(discovery_fdr < 0.05, abs(discovery_effect) >= 0.01) %>%
    arrange(discovery_fdr, protein_id)
}
discovery_all <- bind_rows(lapply(seq_len(nrow(WINDOWS)), function(i) {
  read_discovery_sig(WINDOWS$file[i], WINDOWS$window_key[i], WINDOWS$window_label[i], WINDOWS$window_short[i])
})) %>%
  distinct(window_key, protein_id, .keep_all = TRUE)

source_defs <- tibble::tribble(
  ~source_key, ~source_label,
  "UKB_BasicCovar", "UKB cohort",
  "GenerationScotland", "GS cohort",
  "CARDIA_SD03_derivation", "CARDIA cohort"
)
cardia_sd03 <- fread(file.path(DATA, "Figure3_CARDIA_validation_detail.csv")) %>%
  filter(cardia_key == "CARDIA_SD03_derivation") %>%
  transmute(
    window_key, protein_id, source_key = "CARDIA_SD03_derivation",
    external_present = as_logical_safe(cardia_present),
    external_p = as_numeric_safe(cardia_p),
    external_pip = NA_real_,
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(successfully_validated)
  )
ukb_ext <- fread(file.path(DATA, "Figure3_UKB_BasicCovar_validation_detail.csv")) %>%
  transmute(
    window_key, protein_id, source_key = "UKB_BasicCovar",
    external_present = as_logical_safe(ukb_present),
    external_p = as_numeric_safe(ukb_p),
    external_pip = NA_real_,
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(successfully_validated)
  )
gs_ext <- fread(file.path(DATA, "Figure3_GenerationScotland_validation_detail.csv")) %>%
  transmute(
    window_key, protein_id, source_key = "GenerationScotland",
    external_present = as_logical_safe(gs_present),
    external_p = NA_real_,
    external_pip = as_numeric_safe(gs_pip),
    direction_consistent = as_logical_safe(direction_consistent),
    validation_supported = as_logical_safe(pip_supported_same_direction)
  )
observed <- bind_rows(ukb_ext, gs_ext, cardia_sd03)
external_long <- tidyr::crossing(
  discovery_all %>% select(window_key, window_label, window_short, protein_id, discovery_p, discovery_fdr),
  source_defs
) %>%
  left_join(observed, by = c("window_key", "protein_id", "source_key")) %>%
  left_join(WINDOWS %>% select(window_key, color), by = "window_key") %>%
  mutate(
    external_present = ifelse(is.na(external_present), FALSE, external_present),
    direction_consistent = ifelse(is.na(direction_consistent), FALSE, direction_consistent),
    validation_supported = ifelse(is.na(validation_supported), FALSE, validation_supported),
    evidence_score = case_when(
      source_key == "GenerationScotland" & !is.na(external_pip) ~ pip_evidence(external_pip),
      !is.na(external_p) ~ p_evidence(external_p),
      TRUE ~ NA_real_
    )
  )
nspt_long <- discovery_all %>%
  left_join(WINDOWS %>% select(window_key, color), by = "window_key") %>%
  transmute(
    window_key, window_label, window_short, protein_id,
    source_key = "NSPT",
    source_label = "NSPT cohort",
    external_present = TRUE,
    direction_consistent = TRUE,
    validation_supported = TRUE,
    evidence_score = p_evidence(discovery_p),
    color
  )
plot_long <- external_long %>%
  transmute(
    window_key, window_label, window_short, protein_id,
    source_key, source_label,
    external_present, direction_consistent, validation_supported,
    evidence_score,
    color
  ) %>%
  bind_rows(nspt_long) %>%
  mutate(
    cell_label = case_when(
      source_key == "NSPT" ~ "*",
      source_key != "NSPT" & validation_supported ~ CHECK_MARK,
      TRUE ~ ""
    ),
    fill_score = case_when(
      !external_present ~ NA_real_,
      source_key == "NSPT" ~ evidence_score,
      direction_consistent ~ evidence_score,
      TRUE ~ -evidence_score
    ),
    source_label = factor(source_label, levels = rev(c("NSPT cohort", "UKB cohort", "GS cohort", "CARDIA cohort")))
  )

heatmap_panel <- function(win_key, label = NULL, show_title = FALSE) {
  win <- WINDOWS %>% filter(window_key == win_key)
  prot <- external_long %>%
    filter(window_key == win_key) %>%
    group_by(protein_id) %>%
    summarise(n_supported = sum(validation_supported), best = ifelse(all(is.na(evidence_score)), 0, max(evidence_score, na.rm = TRUE)), .groups = "drop") %>%
    filter(n_supported >= 1) %>%
    arrange(desc(n_supported), desc(best), protein_id) %>%
    pull(protein_id)
  df <- plot_long %>%
    filter(window_key == win_key, protein_id %in% prot) %>%
    mutate(protein_id = factor(protein_id, levels = prot))
  lim <- quantile(abs(df$fill_score), 0.98, na.rm = TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 8
  lim <- max(4, min(40, lim))
  p <- ggplot(df, aes(protein_id, source_label, fill = fill_score)) +
    geom_tile(color = "white", linewidth = 0.12) +
    geom_text(aes(label = cell_label), size = 2.65, color = "#111111", family = "Arial", fontface = "bold") +
    scale_fill_gradient2(low = BLUE, mid = "#F7F7F7", high = win$color, midpoint = 0, limits = c(-lim, lim), oob = squish, na.value = "#E5E7EB") +
    labs(x = NULL, y = NULL, fill = "Evidence", caption = paste0("* NSPT cohort; ", CHECK_MARK, " externally validated")) +
    guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = unit(2.4, "cm"), barheight = unit(0.16, "cm"))) +
    theme_minimal(base_size = 7, base_family = "sans") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = dplyr::case_when(length(prot) > 120 ~ 3.6, length(prot) > 90 ~ 4.0, length(prot) > 60 ~ 4.6, TRUE ~ 5.2), color = "#20242A"),
      axis.text.y = element_text(size = 7, color = "#20242A"),
      panel.grid = element_blank(),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = 6.2),
      legend.text = element_text(size = 5.8),
      legend.margin = margin(0, 0, 0, 0),
      plot.caption = element_text(size = 6.2, hjust = 0, color = "#20242A", margin = margin(t = 1.5)),
      plot.margin = margin(2, 4, 2, 2)
    )
  if (!is.null(label)) {
    p <- p + labs(title = label) + theme(plot.title = element_text(size = 11, face = "bold", hjust = 0))
  }
  p
}

g_panel <- heatmap_panel("short")
supp_a <- heatmap_panel("short", "A")
supp_b <- heatmap_panel("mid", "B")
supp_c <- heatmap_panel("long", "C")

ggsave(file.path(PANELS, "Figure3G_short_validated_once_heatmap_no_title.png"), g_panel, width = 8.27, height = 2.67, dpi = 400, bg = "white")
ggsave(file.path(PANELS, "Figure3G_short_validated_once_heatmap_no_title.pdf"), g_panel, width = 8.27, height = 2.67, device = cairo_pdf, bg = "white")
ggsave(file.path(PANELS, "PWAS_short_validated_once_heatmap.png"), heatmap_panel("short"), width = 8.27, height = 2.59, dpi = 400, bg = "white", limitsize = FALSE)
ggsave(file.path(PANELS, "PWAS_short_validated_once_heatmap.pdf"), heatmap_panel("short"), width = 8.27, height = 2.59, device = cairo_pdf, bg = "white", limitsize = FALSE)
ggsave(file.path(PANELS, "PWAS_mid_validated_once_heatmap.png"), heatmap_panel("mid"), width = 8.27, height = 2.59, dpi = 400, bg = "white", limitsize = FALSE)
ggsave(file.path(PANELS, "PWAS_mid_validated_once_heatmap.pdf"), heatmap_panel("mid"), width = 8.27, height = 2.59, device = cairo_pdf, bg = "white", limitsize = FALSE)
ggsave(file.path(PANELS, "PWAS_long_validated_once_heatmap.png"), heatmap_panel("long"), width = 8.27, height = 2.59, dpi = 400, bg = "white", limitsize = FALSE)
ggsave(file.path(PANELS, "PWAS_long_validated_once_heatmap.pdf"), heatmap_panel("long"), width = 8.27, height = 2.59, device = cairo_pdf, bg = "white", limitsize = FALSE)

main_fig <- plot_grid(
  volcano_block,
  beta_block,
  plot_grid(g_panel, labels = "G", label_size = 11, label_fontface = "bold"),
  ncol = 1,
  rel_heights = c(0.39, 0.37, 0.24)
)
ggsave(file.path(COMBINED, "Figure3_main_A_to_G.pdf"), main_fig, width = 8.27, height = 7.64, device = cairo_pdf, bg = "white")
ggsave(file.path(COMBINED, "Figure3_main_A_to_G.png"), main_fig, width = 8.27, height = 7.64, dpi = 400, bg = "white")

supp_fig <- plot_grid(supp_a, supp_b, supp_c, ncol = 1, rel_heights = c(1, 1, 1))
ggsave(file.path(COMBINED, "Figure3_supp_validated_once_heatmaps.pdf"), supp_fig, width = 8.27, height = 7.64, device = cairo_pdf, bg = "white")
ggsave(file.path(COMBINED, "Figure3_supp_validated_once_heatmaps.png"), supp_fig, width = 8.27, height = 7.64, dpi = 400, bg = "white")

writeLines(c(
  "Figure 3 main and supplementary heatmap prepared.",
  "Main Figure 3 layout: A-C volcano plots; D-F pooled beta-beta validation plots; G short-term validated-once heatmap. Layout height increased to reduce flattened panels.",
  "D-F annotations omit PCC and correlation p-value lines.",
  "G and supplementary heatmaps have no descriptive title/subtitle. NSPT cohort cells are marked with *.",
  file.path(COMBINED, "Figure3_main_A_to_G.pdf"),
  file.path(COMBINED, "Figure3_supp_validated_once_heatmaps.pdf")
), file.path(COMBINED, "Figure3_main_and_supp_README.txt"))

message("Figure 3 outputs written to: ", COMBINED)
