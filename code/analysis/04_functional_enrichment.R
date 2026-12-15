#!/usr/bin/env Rscript
# Run functional enrichment and select Figure 5 display terms from approved inputs.


suppressPackageStartupMessages(library(data.table))

input_dir <- Sys.getenv("NO2_OMICS_ENRICHMENT_INPUT_DIR")
output_dir <- Sys.getenv("NO2_OMICS_OUTPUT_DIR", "results/functional_enrichment")
if (!nzchar(input_dir)) stop("Set NO2_OMICS_ENRICHMENT_INPUT_DIR to approved controlled enrichment inputs.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
read_required <- function(name, columns) {
  path <- file.path(input_dir, name)
  if (!file.exists(path)) stop("Missing controlled input: ", path)
  x <- fread(path)
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(name, " is missing: ", paste(missing, collapse = ", "))
  x
}
clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | x == "" | x %in% c("NA", "N/A")] <- NA_character_
  x
}

signals <- rbindlist(list(
  transform(read_required("ewas_significant_gene_mapping.csv", c("window", "gene_symbol")), omics = "EWAS"),
  transform(read_required("pwas_significant_gene_mapping.csv", c("window", "gene_symbol")), omics = "PWAS")
), fill = TRUE)
signals[, gene_symbol := clean_gene(gene_symbol)]
signals <- unique(signals[window %in% c("short", "mid", "long") & !is.na(gene_symbol), .(omics, window, gene_symbol)])

background <- unique(clean_gene(read_required("unified_background_19682_genes.csv", "gene_symbol")$gene_symbol))
background <- background[!is.na(background)]
if (length(background) != 19682L) stop("The final manuscript requires exactly 19,682 unique background genes; found ", length(background), ".")

gene_sets <- read_required("msigdb_go_kegg_reactome_gene_sets.csv", c("database", "term_id", "term_name", "gene_symbol"))
gene_sets[, gene_symbol := clean_gene(gene_symbol)]
gene_sets <- unique(gene_sets[database %in% c("GO", "GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome") & !is.na(gene_symbol)])
gene_sets <- gene_sets[gene_symbol %in% background]
term_sizes <- gene_sets[, .(set_size = uniqueN(gene_symbol)), by = .(database, term_id, term_name)]
valid_terms <- term_sizes[set_size >= 5L & set_size <= 500L]
gene_sets <- merge(gene_sets, valid_terms, by = c("database", "term_id", "term_name"))

run_ora <- function(query, omics, window) {
  query <- intersect(unique(query), background)
  K <- length(query); N <- length(background)
  if (!K) return(data.table())
  hits <- gene_sets[, .(hit_genes = list(intersect(unique(gene_symbol), query))), by = .(database, term_id, term_name, set_size)]
  hits[, hit_count := lengths(hit_genes)]
  hits[, raw_p := phyper(hit_count - 1L, set_size, N - set_size, K, lower.tail = FALSE)]
  hits[, FDR := p.adjust(raw_p, method = "BH"), by = database]
  hits[, `:=`(omics = omics, window = window, query_gene_count = K, background_gene_count = N,
              hit_genes = vapply(hit_genes, function(x) paste(sort(x), collapse = ";"), character(1)),
              fold_enrichment = ifelse(set_size > 0, (hit_count / K) / (set_size / N), NA_real_))]
  hits[, hit_genes := NULL]
  setcolorder(hits, c("omics", "window", "database", "term_id", "term_name", "raw_p", "FDR",
                      "hit_count", "hit_genes", "set_size", "query_gene_count", "background_gene_count", "fold_enrichment"))
  hits[]
}

enrichment <- rbindlist(lapply(c("EWAS", "PWAS"), function(om) {
  rbindlist(lapply(c("short", "mid", "long"), function(win) {
    run_ora(signals[omics == om & window == win, gene_symbol], om, win)
  }), fill = TRUE)
}), fill = TRUE)
setorder(enrichment, omics, window, database, raw_p, term_id)
fwrite(enrichment, file.path(output_dir, "enrichment_all_statistics.csv"))
shared <- merge(
  enrichment[omics == "EWAS" & raw_p < 0.05, .(window, database, term_id, term_name,
                                                 EWAS_P = raw_p, EWAS_FDR = FDR, EWAS_hit_genes = hit_genes)],
  enrichment[omics == "PWAS" & raw_p < 0.05, .(window, database, term_id, term_name,
                                                 PWAS_P = raw_p, PWAS_FDR = FDR, PWAS_hit_genes = hit_genes)],
  by = c("window", "database", "term_id", "term_name")
)
fwrite(shared, file.path(output_dir, "same_window_shared_terms.csv"))
full_sets <- gene_sets[, .(genes = list(sort(unique(gene_symbol)))), by = .(database, term_id, term_name)]
select_display <- function(x) {
  x <- copy(x[order(raw_p, term_id)])
  x <- x[seq_len(min(.N, 100L))]
  kept <- vector("list", 0L)
  for (i in seq_len(nrow(x))) {
    genes_i <- full_sets[database == x$database[i] & term_id == x$term_id[i], genes][[1]]
    redundant <- any(vapply(kept, function(g) {
      length(intersect(genes_i, g)) / length(union(genes_i, g)) >= 0.5
    }, logical(1)))
    if (!redundant) kept[[length(kept) + 1L]] <- genes_i
    if (length(kept) == 10L) break
  }
  keys <- vapply(kept, function(g) paste(g, collapse = "|"), character(1))
  x[, full_set_key := vapply(seq_len(.N), function(i) paste(full_sets[database == x$database[i] & term_id == x$term_id[i], genes][[1]], collapse = "|"), character(1))]
  x[full_set_key %in% keys][order(raw_p)][1:min(.N, 10L)]
}
selected <- enrichment[, select_display(.SD), by = .(omics, window)]
fwrite(selected, file.path(output_dir, "Figure5AB_selected_terms.csv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))