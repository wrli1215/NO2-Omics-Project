#!/usr/bin/env Rscript
# Purpose: prepare disease-gene node and edge tables for STRING-derived network visualisation.
# Inputs: disease-gene support table and STRING edge table. Outputs: connected node/edge tables.
# Figure: 7. This script does not submit data to STRING or perform new enrichment.

prepare_disease_network <- function(nodes, edges) {
  stopifnot(all(c("id", "type") %in% names(nodes)), all(c("source", "target") %in% names(edges)))
  keep <- unique(c(edges$source, edges$target))
  list(nodes = nodes[nodes$id %in% keep, , drop = FALSE], edges = edges)
}

