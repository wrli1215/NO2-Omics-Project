#!/usr/bin/env Rscript
# Render Figure 2 EWAS panels from approved association and DMR result tables.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(cowplot)
  library(systemfonts)
  library(grid)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
SCRIPT_DIR <- get_script_dir()
BASE <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), winslash = "/", mustWork = TRUE)
DATA <- Sys.getenv("NO2_OMICS_FIGURE2_DATA_DIR", unset = "")
if (!nzchar(DATA) || !dir.exists(DATA)) stop("Set NO2_OMICS_FIGURE2_DATA_DIR to the approved Figure 2 plotting-input directory.")
OUT <- file.path(BASE, "results", "Figure02")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SHORT <- "#B55D60"
MID <- "#5875A4"
LONG <- "#59A14F"
OPPOSITE <- "#D4D4D4"
POINT_GREY <- "#B9BDC2"
GREY_DARK <- "#565B61"
GREY_LIGHT <- "#B7BCC2"
AXIS_COL <- "#333333"
SIG_P <- 5e-8

available_fonts <- unique(systemfonts::system_fonts()$family)
FONT_FAMILY <- "sans"

theme_figure2 <- function(base_size = 7.6) {
  theme_classic(base_family = FONT_FAMILY, base_size = base_size) +
    theme(
      text = element_text(family = FONT_FAMILY, color = "#20242A"),
      axis.title = element_text(size = 7.7),
      axis.text = element_text(size = 6.8, color = "#20242A"),
      axis.line = element_line(linewidth = 0.32, color = AXIS_COL),
      axis.ticks = element_line(linewidth = 0.28, color = AXIS_COL),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      plot.title = element_text(size = 9.8, face = "bold", hjust = 0, margin = margin(b = 1.5)),
      plot.margin = margin(4, 5, 4, 5),
      legend.title = element_text(size = 6.9),
      legend.text = element_text(size = 6.7),
      legend.key.size = unit(2.8, "mm"),
      plot.tag = element_text(size = 14, face = "bold", family = FONT_FAMILY),
      plot.tag.position = c(0.005, 0.995)
    )
}

assert_equal <- function(actual, expected, label) {
  if (!identical(as.numeric(actual), as.numeric(expected))) {
    stop(sprintf("Numeric check failed for %s: got %s, expected %s", label, actual, expected), call. = FALSE)
  }
}

read_ewas <- function(path, include_beta = TRUE) {
  cols <- if (include_beta) c("chr", "pos", "P.Value", "IID", "logFC") else c("chr", "pos", "P.Value", "IID")
  dt <- data.table::fread(path, select = cols, showProgress = FALSE)
  setnames(dt, old = c("P.Value", "IID"), new = c("p", "cpg"))
  if (include_beta) setnames(dt, old = "logFC", new = "beta")
  dt[, chr_num := as.integer(gsub("^chr", "", as.character(chr)))]
  dt <- dt[!is.na(chr_num) & chr_num >= 1 & chr_num <= 22 & !is.na(pos) & !is.na(p)]
  dt[, pos := as.numeric(pos)]
  dt[, p := as.numeric(p)]
  dt[]
}

add_manhattan_x <- function(dt) {
  setorder(dt, chr_num, pos)
  chr_ranges <- dt[, .(min_pos = min(pos), max_pos = max(pos)), by = chr_num][order(chr_num)]
  gap <- 4000000
  current <- 0
  offsets <- numeric(22)
  ticks <- data.frame(chr_num = integer(), tick = numeric())
  for (i in seq_len(nrow(chr_ranges))) {
    chr <- chr_ranges$chr_num[i]
    min_pos <- chr_ranges$min_pos[i]
    max_pos <- chr_ranges$max_pos[i]
    offsets[chr] <- current - min_pos
    ticks <- rbind(ticks, data.frame(chr_num = chr, tick = current + (max_pos - min_pos) / 2))
    current <- current + (max_pos - min_pos) + gap
  }
  dt[, x := pos + offsets[chr_num]]
  list(data = dt, ticks = ticks)
}

make_background_raster <- function(dt, x_min, x_max, y_max, width = 1800, height = 520) {
  bg <- matrix("#FFFFFF00", nrow = height, ncol = width)
  px <- pmax(1L, pmin(width, as.integer((dt$x - x_min) / (x_max - x_min) * (width - 1)) + 1L))
  py <- pmax(1L, pmin(height, height - as.integer(dt$mlogp / y_max * (height - 1))))
  col <- ifelse(dt$chr_num %% 2 == 1, paste0(GREY_DARK, "66"), paste0(GREY_LIGHT, "66"))
  bg[cbind(py, px)] <- col
  as.raster(bg)
}

pretty_top <- function(max_y) {
  raw_top <- max_y * 1.08
  step <- if (raw_top > 20) 5 else 2
  ceiling(raw_top / step) * step
}

make_manhattan <- function(path, title, sig_color, show_x_title = FALSE) {
  dt <- read_ewas(path, include_beta = FALSE)
  mx <- add_manhattan_x(dt)
  dt <- mx$data
  ticks <- mx$ticks
  show_chr <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11,
    12, 13, 14, 15, 16, 17, 18, 19, 20, 22)
  tick_show <- ticks %>%
    filter(chr_num %in% show_chr) %>%
    arrange(match(chr_num, show_chr))
  
  dt[, mlogp := -log10(pmax(p, 1e-300))]
  sig_n <- dt[p < SIG_P, .N]
  y_top <- pretty_top(max(dt$mlogp, na.rm = TRUE))
  x_min <- min(dt$x)
  x_max <- max(dt$x)
  bg <- make_background_raster(dt[p >= SIG_P], x_min, x_max, y_top)
  sig <- as.data.frame(dt[p < SIG_P, .(x, mlogp)])
  rm(dt)
  gc(FALSE)

  ggplot() +
    annotation_raster(bg, xmin = x_min, xmax = x_max, ymin = 0, ymax = y_top, interpolate = FALSE) +
    geom_hline(yintercept = -log10(SIG_P), color = sig_color, linewidth = 0.42, alpha = 0.78) +
    geom_point(data = sig, aes(x = x, y = mlogp), color = sig_color, size = 1.25, alpha = 0.95) +
    annotate("text", x = x_max, y = y_top * 0.965, label = paste0(comma(sig_n), " significant CpGs"),
             hjust = 1, vjust = 1, size = 2.35, family = FONT_FAMILY, fontface = "bold", color = sig_color) +
    scale_x_continuous(breaks = tick_show$tick, labels = tick_show$chr_num, expand = expansion(mult = c(0.003, 0.003))) +
    scale_y_continuous(limits = c(0, y_top), breaks = scales::breaks_pretty(n = 5), expand = expansion(mult = c(0, 0))) +
    labs(title = title, x = if (show_x_title) "Chromosome" else NULL, y = expression(-log[10](P))) +
    coord_cartesian(clip = "off") +
    theme_figure2() +
    theme(
      panel.grid = element_blank(), plot.title = element_text(color = "#111111"),
      axis.title.x = element_text(size = 7, margin = margin(t = 2)),
      axis.title.y = element_text(margin = margin(r = 2)),
      axis.text.x = element_text(size = 6.0, margin = margin(t = 1.0)),
      plot.margin = margin(5, 5, 3, 5))
    }

build_overlap_segments <- function(dmrs) {
  rows <- list()
  idx <- 1L
  for (chrom in unique(dmrs$chr)) {
    sub <- dmrs %>% filter(chr == chrom) %>% arrange(start)
    merged <- list()
    for (i in seq_len(nrow(sub))) {
      r <- sub[i, ]
      if (length(merged) == 0 || r$start > merged[[length(merged)]]$end) {
        merged[[length(merged) + 1L]] <- list(chr = chrom, start = as.integer(r$start), end = as.integer(r$end))
      } else {
        merged[[length(merged)]]$end <- max(merged[[length(merged)]]$end, as.integer(r$end))
      }
    }
    for (seg in merged) {
      mem <- c()
      for (term in c("no2_0m", "no2_0y", "no2_10y")) {
        hit <- sub %>% filter(term == !!term, start <= seg$end, end >= seg$start)
        if (nrow(hit) > 0) mem <- c(mem, term)
      }
      rows[[idx]] <- data.frame(chr = seg$chr, start = seg$start, end = seg$end,
                                membership = paste(mem, collapse = "|"), n_windows = length(mem))
      idx <- idx + 1L
    }
  }
  bind_rows(rows)
}

load_validation_data <- function() {
  sap_sum <- read.csv(file.path(DATA, "SAPALDIA_validation_summary.csv"), check.names = FALSE)
  kor_sum <- read.csv(file.path(DATA, "Korean_COPD_validation_summary.csv"), check.names = FALSE)
  sap_det <- read.csv(file.path(DATA, "SAPALDIA_validation_detail.csv"), check.names = FALSE)
  kor_det <- read.csv(file.path(DATA, "Korean_COPD_validation_detail.csv"), check.names = FALSE)
  list(sap_sum = sap_sum, kor_sum = kor_sum, sap_det = sap_det, kor_det = kor_det)
}

check_numbers <- function(val, dmrs, segs) {
  sig_counts <- c(short = read_ewas(file.path(DATA, "no2_0m.txt"), FALSE)[p < SIG_P, .N],
                  mid = read_ewas(file.path(DATA, "no2_0y.txt"), FALSE)[p < SIG_P, .N],
                  long = read_ewas(file.path(DATA, "no2_10y.txt"), FALSE)[p < SIG_P, .N])
  assert_equal(sig_counts["short"], 114, "EWAS short significant CpGs")
  assert_equal(sig_counts["mid"], 1372, "EWAS mid significant CpGs")
  assert_equal(sig_counts["long"], 62, "EWAS long significant CpGs")

  dmr_counts <- dmrs %>% count(term) %>% tibble::deframe()
  assert_equal(dmr_counts[["no2_0m"]], 21, "DMR short")
  assert_equal(dmr_counts[["no2_0y"]], 303, "DMR mid")
  assert_equal(dmr_counts[["no2_10y"]], 25, "DMR long")

  overlap_counts <- segs %>% count(membership) %>% tibble::deframe()
  get_count <- function(name) if (name %in% names(overlap_counts)) overlap_counts[[name]] else 0
  assert_equal(get_count("no2_0m|no2_0y|no2_10y"), 8, "DMR all three")
  assert_equal(get_count("no2_0m|no2_0y"), 9, "DMR short+mid only")
  assert_equal(get_count("no2_0y|no2_10y"), 17, "DMR mid+long only")
  assert_equal(get_count("no2_0m"), 4, "DMR short only")
  assert_equal(get_count("no2_0y"), 269, "DMR mid only")
  assert_equal(get_count("no2_10y"), 0, "DMR long only")
  assert_equal(get_count("no2_0m|no2_10y"), 0, "DMR short+long only")

  sap <- val$sap_sum %>% filter(sapaldia_model == "MultiExposure", window_key %in% c("short", "mid", "long")) %>% arrange(match(window_key, c("short", "mid", "long")))
  kor <- val$kor_sum %>% filter(window_key %in% c("short", "mid", "long")) %>% arrange(match(window_key, c("short", "mid", "long")))
  stopifnot(identical(as.integer(sap$n_common_with_sapaldia), c(47L, 555L, 22L)))
  stopifnot(identical(as.integer(sap$n_direction_consistent), c(32L, 325L, 12L)))
  stopifnot(identical(as.integer(kor$n_common_with_external), c(41L, 523L, 16L)))
  stopifnot(identical(as.integer(kor$n_direction_consistent), c(18L, 206L, 9L)))

  sap_overall <- val$sap_sum %>% filter(sapaldia_model == "MultiExposure", window_key == "overall")
  kor_overall <- val$kor_sum %>% filter(window_key == "overall")
  stopifnot(abs(sap_overall$pcc_discovery_beta_vs_sapaldia_beta - 0.185066) < 1e-5)
  stopifnot(abs(kor_overall$pcc_discovery_beta_vs_external_beta - (-0.108715)) < 1e-5)
  invisible(TRUE)
}

make_direction_panel <- function(val) {
  sap <- val$sap_sum %>%
    filter(
      sapaldia_model == "MultiExposure",
      window_key %in% c("short", "mid", "long")
    ) %>%
    transmute(
      cohort = "SAPALDIA",
      window_key,
      n = n_common_with_sapaldia,
      same = n_direction_consistent
    )
  kor <- val$kor_sum %>%
    filter(
      window_key %in% c("short", "mid", "long")
    ) %>%
    transmute(
      cohort = "Korean COPD",
      window_key,
      n = n_common_with_external,
      same = n_direction_consistent
    )
  df <- bind_rows(sap, kor) %>%
    mutate(
      x = case_when(
        cohort == "SAPALDIA" &
          window_key == "short" ~ 1,
        
        cohort == "SAPALDIA" &
          window_key == "mid" ~ 2,
        
        cohort == "SAPALDIA" &
          window_key == "long" ~ 3,
        
        cohort == "Korean COPD" &
          window_key == "short" ~ 4.4,
        
        cohort == "Korean COPD" &
          window_key == "mid" ~ 5.4,
        
        TRUE ~ 6.4
      ),
      label = recode(
        window_key,
        short = "Short",
        mid = "Mid",
        long = "Long"
      ),
      same_pct = same / n * 100,
      opp_pct = 100 - same_pct
    )
  seg <- bind_rows(
    df %>%
      transmute(
        x,
        label,
        
        ymin = 0,
        ymax = same_pct,
        fill_key = label,
        text_col = "white",
        text_y = same_pct / 2,
        text = sprintf("%.1f%%", same_pct)
      ),
    df %>%
      transmute(
        x,
        label,
        
        ymin = same_pct,
        ymax = 100,
        
        fill_key = "Opposite",
        text_col = "#333333",
        text_y = same_pct + opp_pct / 2,
        
        text = sprintf("%.1f%%", opp_pct)
      )
  )
  fill_values <- c(
    Opposite = OPPOSITE,
    Short = SHORT,
    Mid = MID,
    Long = LONG
  )
  legend_labels <- c(
    Opposite = "Opposite direction",
    Short = "Same: Short",
    Mid = "Same: Mid",
    Long = "Same: Long"
  )
  ggplot() +
  geom_rect(
    data = seg,
    aes(
      xmin = x - 0.37,
      xmax = x + 0.37,
      ymin = ymin,
      ymax = ymax,
      fill = fill_key
    ),
    color = "#888888",
    linewidth = 0.16
  ) +
  geom_text(
    data = seg,
    aes(
      x = x,
      y = text_y,
      label = text,
      color = text_col
    ),
    
    size = 1.8,
    family = FONT_FAMILY,
    fontface = "bold",
    show.legend = FALSE
  ) +
  geom_text(
    data = df,
    aes(
      x = x,
      y = 104,
      label = paste0("n=", n)
    ),
    
    size = 2.0,
    family = FONT_FAMILY
  ) +
  annotate(
    "segment",
    x = 0.65,
    xend = 3.35,
    y = -9.5,
    yend = -9.5,
    linewidth = 0.25
  ) +
    annotate(
      "segment",
      x = 0.65,
      xend = 0.65,
      y = -8.2,
      yend = -10.8,
      linewidth = 0.25
    ) +
    annotate(
      "segment",
      x = 3.35,
      xend = 3.35,
      y = -8.2,
      yend = -10.8,
      linewidth = 0.25
    ) +
  annotate(
    "segment",
    x = 4.05,
    xend = 6.75,
    y = -9.5,
    yend = -9.5,
    linewidth = 0.25
  ) +
    annotate(
      "segment",
      x = 4.05,
      xend = 4.05,
      y = -8.2,
      yend = -10.8,
      linewidth = 0.25
    ) +
    annotate(
      "segment",
      x = 6.75,
      xend = 6.75,
      y = -8.2,
      yend = -10.8,
      linewidth = 0.25
    ) +
  
  annotate(
    "text",
    x = 2,
    y = -15.8,
    label = "SAPALDIA",
    size = 2.15,
    family = FONT_FAMILY
  ) +
    
    annotate(
      "text",
      x = 5.4,
      y = -15.8,
      label = "Korean COPD",
      size = 2.15,
      family = FONT_FAMILY
    ) +
  scale_fill_manual(
    values = fill_values,
    breaks = names(fill_values),
    labels = legend_labels,
    name = NULL
  ) +
    scale_color_identity() +
  scale_y_continuous(
    limits = c(-20, 110),
    breaks = c(0, 25, 50, 75, 100),
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    breaks = df$x,
    labels = df$label,
    limits = c(0.35, 7.05),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Matched CpGs (%)"
  ) +
  theme_figure2() +
    
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(
        5, 4, 4, 4
      )
    )
}

format_p <- function(p) {
  if (is.na(p)) return("P = NA")
  if (p < 0.001) {
    exp <- floor(log10(p))
    mant <- p / 10^exp
    return(sprintf("P = %.2f x 10^%d", mant, exp))
  }
  sprintf("P = %.3f", p)
}

make_beta_panel <- function(val, source = c("sapaldia", "korean")) {
  source <- match.arg(source)
  if (source == "sapaldia") {
    detail <- val$sap_det %>% filter(sapaldia_model == "MultiExposure", sapaldia_present %in% c(TRUE, "True", "TRUE", "1", 1))
    summary <- val$sap_sum %>% filter(sapaldia_model == "MultiExposure", window_key == "overall")
    y_col <- "sapaldia_beta"
    n <- summary$n_common_with_sapaldia
    pcc <- summary$pcc_discovery_beta_vs_sapaldia_beta
    pval <- summary$pcc_p_value_fisher_z
    EXTERNAL_EWAS_COHORT = "SAPALDIA EWAS beta"
  } else {
    detail <- val$kor_det %>% filter(korean_present %in% c(TRUE, "True", "TRUE", "1", 1))
    summary <- val$kor_sum %>% filter(window_key == "overall")
    y_col <- "korean_beta"
    n <- summary$n_common_with_external
    pcc <- summary$pcc_discovery_beta_vs_external_beta
    pval <- summary$pcc_p_value_fisher_z
    EXTERNAL_EWAS_COHORT = "Korean COPD EWAS beta"
  }
  detail <- detail %>%
    mutate(external_beta = .data[[y_col]], point_color = if_else(direction_consistent %in% c(TRUE, "True", "TRUE", "1", 1), recode(window_key, short = SHORT, mid = MID, long = LONG), POINT_GREY))
  rng <- range(c(detail$discovery_beta, detail$external_beta), na.rm = TRUE)
  pad <- diff(rng) * 0.06
  rng <- rng + c(-pad, pad)
  stat_label <- paste0("N = ", n, "\nPCC = ", sprintf("%.3f", pcc), "\n", format_p(pval))

  ggplot(detail, aes(x = discovery_beta, y = external_beta)) +
    geom_abline(slope = 1, intercept = 0, color = "#666666", linewidth = 0.45) +
    geom_point(aes(color = point_color), size = 1.18, alpha = 0.72, show.legend = FALSE) +
    annotate("label", x = rng[1], y = rng[2], label = stat_label, hjust = 0, vjust = 1,
             family = FONT_FAMILY, size = 2.35, lineheight = 1.04, fill = "#F4F6F8", color = "#20242A", label.size = 0) +
    scale_color_identity() +
    scale_x_continuous(limits = rng, breaks = scales::breaks_pretty(n = 4)) +
    scale_y_continuous(limits = rng, breaks = scales::breaks_pretty(n = 4)) +
    coord_cartesian(xlim = rng, ylim = rng, clip = "off") +
    labs(x = "NSPT EWAS beta", y = EXTERNAL_EWAS_COHORT) +
    theme_figure2() +
    theme(panel.grid.major = element_blank(), plot.margin = margin(5, 5, 4, 5))
}

make_blank_g <- function() {
  ggplot() + theme_void(base_family = FONT_FAMILY) +
    theme(plot.background = element_rect(fill = "white", color = NA), plot.margin = margin(4, 4, 4, 4),
          plot.tag = element_text(size = 14, face = "bold", family = FONT_FAMILY), plot.tag.position = c(0.005, 0.995))
}

make_h_panel <- function(dmrs, segs) {
  pattern_order <- c("no2_0m|no2_0y|no2_10y", "no2_0m|no2_0y", "no2_0y|no2_10y", "no2_0m", "no2_0y")
  pattern_counts <- segs %>% count(membership)
  pat <- tibble(membership = pattern_order) %>%
    left_join(pattern_counts, by = "membership") %>%
    mutate(n = replace_na(n, 0L), y = rev(seq_along(membership)))
  terms <- c("no2_0m", "no2_0y", "no2_10y")
  term_labels <- c("Short", "Mid", "Long")
  mat <- expand.grid(membership = pattern_order, term = terms, stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    left_join(pat %>% select(membership, y), by = "membership") %>%
    mutate(
      present = mapply(function(m, t) t %in% strsplit(m, "\\|")[[1]], membership, term),
      term_label = factor(recode(term, no2_0m = "Short", no2_0y = "Mid", no2_10y = "Long"), levels = term_labels),
      x = as.numeric(term_label),
      col = recode(term, no2_0m = SHORT, no2_0y = MID, no2_10y = LONG)
    )
  bars <- pat %>% mutate(x0 = 3.55, xend = 3.55 + log10(n + 1) * 1.42)
  present_lines <- mat %>% filter(present) %>% group_by(membership, y) %>% summarise(xmin = min(x), xmax = max(x), .groups = "drop")
  legend_df <- tibble(x = c(0.82, 1.72, 2.58), y = 5.95, label = term_labels, col = c(SHORT, MID, LONG))

  ggplot() +
    geom_point(data = legend_df, aes(x = x, y = y, color = col), size = 2.15, show.legend = FALSE) +
    geom_text(data = legend_df, aes(x = x + 0.13, y = y, label = label), hjust = 0, vjust = 0.5,
              size = 2.05, family = FONT_FAMILY, color = "#20242A") +
    geom_segment(data = present_lines, aes(x = xmin, xend = xmax, y = y, yend = y), color = "#9B9B9B", linewidth = 0.30) +
    geom_point(data = mat %>% filter(!present), aes(x = x, y = y), shape = 21, size = 2.10,
               fill = "white", color = "#C5CBD2", stroke = 0.32) +
    geom_point(data = mat %>% filter(present), aes(x = x, y = y, color = col), size = 2.25, show.legend = FALSE) +
    geom_segment(data = bars, aes(x = x0, xend = xend, y = y, yend = y), color = "#666666", linewidth = 5.2, lineend = "butt") +
    geom_text(data = bars, aes(x = xend + 0.13, y = y, label = n), hjust = 0, size = 2.08, family = FONT_FAMILY, fontface = "bold") +
    annotate("text", x = 1:3, y = 0.32, label = term_labels, size = 1.95, family = FONT_FAMILY, angle = 35, hjust = 1) +
    annotate("segment", x = 3.55, xend = 3.55 + log10(101) * 1.42, y = 0.50, yend = 0.50, linewidth = 0.22) +
    annotate("segment", x = 3.55, xend = 3.55, y = 0.44, yend = 0.56, linewidth = 0.22) +
    annotate("segment", x = 3.55 + log10(11) * 1.42, xend = 3.55 + log10(11) * 1.42, y = 0.44, yend = 0.56, linewidth = 0.22) +
    annotate("segment", x = 3.55 + log10(101) * 1.42, xend = 3.55 + log10(101) * 1.42, y = 0.44, yend = 0.56, linewidth = 0.22) +
    annotate("text", x = c(3.55, 3.55 + log10(11) * 1.42, 3.55 + log10(101) * 1.42), y = 0.24,
             label = c("1", "10", "100"), size = 1.75, family = FONT_FAMILY) +
    annotate("text", x = 4.92, y = -0.06, label = "Merged DMR regions (log10 scale)", size = 1.78, family = FONT_FAMILY) +
    scale_color_identity() +
    coord_cartesian(xlim = c(0.25, 7.05), ylim = c(-0.20, 6.25), clip = "off") +
    theme_void(base_family = FONT_FAMILY) +
    theme(
      plot.margin = margin(4, 3, 4, 4),
      plot.tag = element_text(size = 14, face = "bold", family = FONT_FAMILY),
      plot.tag.position = c(0.005, 0.995)
    )
}

region_label_mb <- function(chr, start, end) {
  sprintf("%s:%.3f-%.3f Mb", chr, start / 1e6, end / 1e6)
}

make_i_panel <- function(dmrs, segs) {
  triple <- segs %>% filter(membership == "no2_0m|no2_0y|no2_10y") %>% arrange(chr, start)
  nonzero <- dmrs$sidak[dmrs$sidak > 0]
  zero_floor <- min(nonzero, na.rm = TRUE) / 10
  terms <- c("no2_0m", "no2_0y", "no2_10y")
  rows <- list()
  idx <- 1L
  for (i in seq_len(nrow(triple))) {
    seg <- triple[i, ]
    for (term in terms) {
      sub <- dmrs %>% filter(term == !!term, chr == seg$chr, start <= seg$end, end >= seg$start) %>% arrange(sidak)
      if (nrow(sub) > 0) {
        best <- sub[1, ]
        rows[[idx]] <- data.frame(region = region_label_mb(seg$chr, seg$start, seg$end), term = term,
                                  sidak = best$sidak, sidak_plot = ifelse(best$sidak == 0, zero_floor, best$sidak),
                                  nprobe = best$nprobe, stringsAsFactors = FALSE)
        idx <- idx + 1L
      }
    }
  }
  dat <- bind_rows(rows) %>%
    mutate(term_label = factor(recode(term, no2_0m = "Short", no2_0y = "Mid", no2_10y = "Long"), levels = c("Short", "Mid", "Long")),
           region = factor(region, levels = rev(unique(region))), mlog_sidak = -log10(sidak_plot))

  ggplot(dat, aes(x = term_label, y = region)) +
    geom_point(aes(size = nprobe, fill = mlog_sidak), shape = 21, color = "white", stroke = 0.25) +
    scale_fill_gradientn(colors = c("#FDEBEC", "#F6B3AE", "#E46F61", "#B9342D", "#6F0D0D"), name = expression(-log[10]("Sidak P"))) +
    scale_size_area(max_size = 4.3, breaks = c(3, 6, 8), name = "No. of CpGs") +
    labs(x = NULL, y = NULL) +
    theme_figure2() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank(),
          axis.text.x = element_text(size = 6.8, face = "bold"), axis.text.y = element_text(size = 5.5),
          legend.position = "right", legend.box = "vertical", legend.key.height = unit(2.7, "mm"), legend.key.width = unit(2.3, "mm"),
          plot.margin = margin(4, 4, 4, 5)) +
    guides(fill = guide_colorbar(barheight = unit(16, "mm"), barwidth = unit(2.2, "mm"), title.position = "right"),
           size = guide_legend(override.aes = list(fill = "#E46F61"), order = 2))
}

main <- function() {
  val <- load_validation_data()
  all_dmrs <- read.csv(file.path(DATA, "all_combp_results.csv"), check.names = FALSE)
  dmrs <- all_dmrs %>% filter(term %in% c("no2_0m", "no2_0y", "no2_10y"), sidak < 0.05, nprobe >= 3)
  segs <- build_overlap_segments(dmrs)
  check_numbers(val, dmrs, segs)

  pA <- make_manhattan(file.path(DATA, "no2_0m.txt"), "Short-term", SHORT, FALSE)
  pB <- make_manhattan(file.path(DATA, "no2_0y.txt"), "Mid-term", MID, FALSE)
  pC <- make_manhattan(file.path(DATA, "no2_10y.txt"), "Long-term", LONG, TRUE)
  pD <- make_direction_panel(val)
  pE <- make_beta_panel(val, "sapaldia")
  pF <- make_beta_panel(val, "korean")
  pG <- make_blank_g()
  pH <- make_h_panel(dmrs, segs)
  pI <- make_i_panel(dmrs, segs)

  label_args <- list(label_size = 11, label_fontfamily = FONT_FAMILY, label_fontface = "bold",
                     label_x = 0.006, label_y = 0.992, hjust = 0, vjust = 1)
  top_left <- cowplot::plot_grid(pA, pB, pC, ncol = 1, align = "v", axis = "lr",
                                 rel_heights = c(1, 1, 1), labels = c("A", "B", "C"),
                                 label_size = label_args$label_size, label_fontfamily = label_args$label_fontfamily,
                                 label_fontface = label_args$label_fontface, label_x = label_args$label_x,
                                 label_y = label_args$label_y, hjust = label_args$hjust, vjust = label_args$vjust)
  top_right <- cowplot::plot_grid(pD, pE, pF, ncol = 1, align = "v", axis = "lr",
                                  rel_heights = c(1, 1, 1), labels = c("D", "E", "F"),
                                  label_size = label_args$label_size, label_fontfamily = label_args$label_fontfamily,
                                  label_fontface = label_args$label_fontface, label_x = label_args$label_x,
                                  label_y = label_args$label_y, hjust = label_args$hjust, vjust = label_args$vjust)
  top_block <- cowplot::plot_grid(top_left, top_right, ncol = 2, align = "h", axis = "tb", rel_widths = c(2, 1))
  bottom_block <- cowplot::plot_grid(pG, pH, pI, ncol = 3, align = "h", axis = "tb",
                                     rel_widths = c(1, 1, 1), labels = c("G", "H", "I"),
                                     label_size = label_args$label_size, label_fontfamily = label_args$label_fontfamily,
                                     label_fontface = label_args$label_fontface, label_x = label_args$label_x,
                                     label_y = label_args$label_y, hjust = label_args$hjust, vjust = label_args$vjust)
  final_plot <- cowplot::plot_grid(top_block, bottom_block, ncol = 1, align = "v", axis = "lr", rel_heights = c(3.35, 1.0))

  width_mm <- 180
  height_mm <- 212
  save_pdf <- function(path) {
    if (capabilities("cairo")) {
      ggsave(path, final_plot, width = width_mm, height = height_mm, units = "mm", device = cairo_pdf, family = FONT_FAMILY)
    } else {
      ggsave(path, final_plot, width = width_mm, height = height_mm, units = "mm", device = "pdf", family = FONT_FAMILY)
    }
  }

  prefix <- "Figure2_redesigned"
  pdf_out <- file.path(OUT, paste0(prefix, ".pdf"))
  pdf_ok <- tryCatch({ save_pdf(pdf_out); TRUE }, error = function(e) { message("Primary PDF path unavailable: ", conditionMessage(e)); FALSE })
  if (!pdf_ok) {
    prefix <- "Figure2_redesigned_revised"
    pdf_out <- file.path(OUT, paste0(prefix, ".pdf"))
    save_pdf(pdf_out)
  }
  svg_out <- file.path(OUT, paste0(prefix, ".svg"))
  png_out <- file.path(OUT, paste0(prefix, ".png"))

  grDevices::svg(svg_out, width = width_mm / 25.4, height = height_mm / 25.4, family = FONT_FAMILY, onefile = TRUE)
  print(final_plot)
  grDevices::dev.off()
  ragg::agg_png(png_out, width = width_mm, height = height_mm, units = "mm", res = 600, background = "white")
  print(final_plot)
  grDevices::dev.off()
  message("Figure 2 redesigned outputs written to: ", OUT, " with prefix ", prefix)
}

main()
