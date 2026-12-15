#!/usr/bin/env Rscript
# Calculate deterministic cross-omics functional co-membership counts from approved gene mappings.

suppressPackageStartupMessages(library(data.table))

input_dir <- Sys.getenv("NO2_OMICS_COMEMBERSHIP_INPUT_DIR")
output_dir <- Sys.getenv("NO2_OMICS_OUTPUT_DIR", "results/functional_comembership")
if (!nzchar(input_dir)) stop("Set NO2_OMICS_COMEMBERSHIP_INPUT_DIR to approved controlled inputs.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_required <- function(name, columns) {
  x <- fread(file.path(input_dir, name))
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(name, " is missing: ", paste(missing, collapse = ", "))
  x
}
clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | x == "" | x %in% c("NA", "N/A")] <- NA_character_
  x
}

ewas <- read_required("ewas_significant_gene_mapping.csv", c("gene_symbol"))
pwas <- read_required("pwas_significant_gene_mapping.csv", c("gene_symbol"))
gene_sets <- read_required("gene_sets.csv", c("database", "term_id", "gene_symbol"))
gene_sets[, gene_symbol := clean_gene(gene_symbol)]
gene_sets <- unique(gene_sets[database %in% c("GO", "GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome") & !is.na(gene_symbol)])
term_size <- gene_sets[, .(set_size = uniqueN(gene_symbol)), by = .(database, term_id)]
gene_sets <- merge(gene_sets, term_size[set_size >= 5L & set_size <= 300L], by = c("database", "term_id"))

ewas_genes <- unique(clean_gene(ewas$gene_symbol)); ewas_genes <- ewas_genes[!is.na(ewas_genes)]
pwas_genes <- unique(clean_gene(pwas$gene_symbol)); pwas_genes <- pwas_genes[!is.na(pwas_genes)]
same_gene <- intersect(ewas_genes, pwas_genes)

records <- gene_sets[gene_symbol %in% union(ewas_genes, pwas_genes),
  .(ewas_gene_count = uniqueN(intersect(gene_symbol, ewas_genes)),
    pwas_gene_count = uniqueN(intersect(gene_symbol, pwas_genes))),
  by = .(database, term_id)]
records <- records[ewas_gene_count > 0L & pwas_gene_count > 0L]
pair_term_records <- sum(records$ewas_gene_count * records$pwas_gene_count) -
  sum(vapply(seq_len(nrow(records)), function(i) {
    genes <- gene_sets[database == records$database[i] & term_id == records$term_id[i], gene_symbol]
    length(intersect(genes, same_gene))
  }, numeric(1)))

summary <- data.table(
  metric = c("same_gene_pairs", "functional_co_membership_pair_term_records"),
  value = c(length(same_gene), pair_term_records),
  definition = c(
    "Unique genes supported by both EWAS and PWAS mappings after across-window pooling.",
    "Cross-gene EWAS-PWAS pair-by-functional-term records; identical-gene self-pairs are excluded."
  )
)
fwrite(summary, file.path(output_dir, "functional_comembership_counts.csv"))
