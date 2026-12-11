#!/usr/bin/env Rscript
# Purpose: create fixed-seed, non-identifiable demo inputs for the public workflow.
# Inputs: none. Outputs: CSV files in data/demo/. Figures: all (illustrative only).

write_demo_inputs <- function(root) {
  set.seed(20261210)
  demo <- file.path(root, "data", "demo")
  dir.create(demo, recursive = TRUE, showWarnings = FALSE)
  n <- 48
  meta <- data.frame(
    participant_id = sprintf("demo_%02d", seq_len(n)),
    no2_short = scale(rnorm(n))[, 1],
    age = round(rnorm(n, 55, 8), 1),
    sex = rep(c("Female", "Male"), length.out = n),
    stringsAsFactors = FALSE
  )
  write.csv(meta, file.path(demo, "participant_metadata_demo.csv"), row.names = FALSE)
  make_matrix <- function(prefix, n_feature, exposure_effect) {
    features <- paste0(prefix, seq_len(n_feature))
    x <- sapply(seq_len(n_feature), function(j) {
      beta <- if (j <= 3) exposure_effect[j] else rnorm(1, 0, 0.05)
      0.5 + beta * meta$no2_short + 0.008 * scale(meta$age)[, 1] + rnorm(n, 0, 0.07)
    })
    out <- data.frame(participant_id = meta$participant_id, x, check.names = FALSE)
    names(out)[-1] <- features
    out
  }
  write.csv(make_matrix("cg_demo_", 12, c(0.16, -0.13, 0.10)), file.path(demo, "methylation_demo.csv"), row.names = FALSE)
  write.csv(make_matrix("protein_demo_", 10, c(0.22, -0.17, 0.12)), file.path(demo, "protein_demo.csv"), row.names = FALSE)
  pathways <- data.frame(
    term = c("Cell adhesion", "Inflammatory signalling", "Vesicle transport", "Platelet activation", "RNA localisation", "Oxidative stress"),
    overlap = c(9, 7, 6, 5, 4, 3),
    set_size = c(45, 32, 39, 28, 31, 24),
    background_size = 250,
    selected_for_figure = TRUE,
    stringsAsFactors = FALSE
  )
  write.csv(pathways, file.path(demo, "enrichment_terms_demo.csv"), row.names = FALSE)
  convergence <- data.frame(
    gene = paste0("GENE", 1:12),
    ewas_beta = rnorm(12, 0.08, 0.08),
    pwas_beta = rnorm(12, 0.10, 0.09),
    shared = rep(c(TRUE, FALSE), each = 6),
    stringsAsFactors = FALSE
  )
  write.csv(convergence, file.path(demo, "crossomics_demo.csv"), row.names = FALSE)
  nodes <- data.frame(
    id = c("Asthma", "COPD", "Heart disease", "Stroke", paste0("GENE", 1:8)),
    type = c(rep("disease", 4), rep("gene", 8)),
    system = c("Respiratory", "Respiratory", "Cardiovascular", "Cardiovascular", rep("Molecular", 8)),
    stringsAsFactors = FALSE
  )
  edges <- data.frame(
    source = c("Asthma", "COPD", "Heart disease", "Stroke", "GENE1", "GENE2", "GENE3", "GENE5", "GENE6", "GENE7"),
    target = c("GENE1", "GENE2", "GENE3", "GENE4", "GENE5", "GENE6", "GENE7", "GENE8", "GENE1", "GENE3"),
    stringsAsFactors = FALSE
  )
  write.csv(nodes, file.path(demo, "network_nodes_demo.csv"), row.names = FALSE)
  write.csv(edges, file.path(demo, "network_edges_demo.csv"), row.names = FALSE)
  invisible(demo)
}

