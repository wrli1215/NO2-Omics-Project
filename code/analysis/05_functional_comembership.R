#!/usr/bin/env Rscript
# Estimate observed-versus-expected cross-omics functional co-membership for Figure 6.


suppressPackageStartupMessages(library(data.table))

input_dir <- Sys.getenv("NO2_OMICS_COMEMBERSHIP_INPUT_DIR")
output_dir <- Sys.getenv("NO2_OMICS_OUTPUT_DIR", "results/functional_comembership")
B <- as.integer(Sys.getenv("NO2_OMICS_BOOTSTRAP_B", "10000"))
seed <- as.integer(Sys.getenv("NO2_OMICS_BOOTSTRAP_SEED", "20260813"))
if (!nzchar(input_dir)) stop("Set NO2_OMICS_COMEMBERSHIP_INPUT_DIR to approved controlled inputs.")
if (is.na(B) || B < 1L) stop("NO2_OMICS_BOOTSTRAP_B must be a positive integer.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
read_required <- function(name, columns) {
  p <- file.path(input_dir, name)
  if (!file.exists(p)) stop("Missing controlled input: ", p)
  x <- fread(p)
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(name, " is missing: ", paste(missing, collapse = ", "))
  x
}
clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | x == "" | x %in% c("NA", "N/A")] <- NA_character_
  x
}

ewas_signal <- unique(clean_gene(read_required("ewas_significant_gene_mapping.csv", "gene_symbol")$gene_symbol))
pwas_signal <- unique(clean_gene(read_required("pwas_significant_gene_mapping.csv", "gene_symbol")$gene_symbol))
ewas_signal <- ewas_signal[!is.na(ewas_signal)]
pwas_signal <- pwas_signal[!is.na(pwas_signal)]

gene_term <- read_required("gene_sets.csv", c("database", "term_id", "gene_symbol"))
gene_term[, gene_symbol := clean_gene(gene_symbol)]
gene_term <- unique(gene_term[!is.na(gene_symbol) & database %in% c("GO", "GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome")])
gene_term[, database_group := fifelse(database %in% c("GO", "GO_BP", "GO_MF", "GO_CC"), "GO", database)]
pathway_genes <- unique(gene_term$gene_symbol)

assay_ewas <- intersect(unique(clean_gene(read_required("ewas_measurable_genes.csv", "gene_symbol")$gene_symbol)), pathway_genes)
assay_pwas <- intersect(unique(clean_gene(read_required("pwas_measurable_genes.csv", "gene_symbol")$gene_symbol)), pathway_genes)
assay_ewas <- assay_ewas[!is.na(assay_ewas)]; assay_pwas <- assay_pwas[!is.na(assay_pwas)]
count_metrics <- function(e_genes, p_genes, scope) {
  dbs <- if (scope == "Combined") c("GO", "KEGG", "Reactome") else scope
  gt <- gene_term[database_group %in% dbs & gene_symbol %in% union(e_genes, p_genes)]
  if (!nrow(gt)) return(c(unique_pairs = 0, pair_term_records = 0))
  terms <- unique(gt[, .(database_group, term_id)])
  pairs <- rbindlist(lapply(seq_len(nrow(terms)), function(i) {
    t <- terms[i]
    term_genes <- unique(gt[database_group == t$database_group & term_id == t$term_id, gene_symbol])
    a <- intersect(e_genes, term_genes); b <- intersect(p_genes, term_genes)
    if (!length(a) || !length(b)) return(NULL)
    z <- CJ(EWAS_gene = a, PWAS_gene = b, unique = TRUE)
    z <- z[EWAS_gene != PWAS_gene]
    if (nrow(z)) z[, term_key := paste(t$database_group, t$term_id, sep = "||")]
    z
  }), fill = TRUE)
  if (!nrow(pairs)) return(c(unique_pairs = 0, pair_term_records = 0))
  c(unique_pairs = uniqueN(pairs[, .(EWAS_gene, PWAS_gene)]),
    pair_term_records = uniqueN(pairs[, .(EWAS_gene, PWAS_gene, term_key)]))
}

scopes <- c("Combined", "GO", "KEGG", "Reactome")
backgrounds <- list(
  HUMAN_ALL = list(EWAS = pathway_genes, PWAS = pathway_genes),
  ASSAY_SPECIFIC = list(EWAS = assay_ewas, PWAS = assay_pwas)
)

set.seed(seed)
rows <- list(); k <- 0L
for (background_name in names(backgrounds)) {
  bg <- backgrounds[[background_name]]
  observed_e <- intersect(ewas_signal, bg$EWAS)
  observed_p <- intersect(pwas_signal, bg$PWAS)
  if (length(observed_e) > length(bg$EWAS) || length(observed_p) > length(bg$PWAS)) stop("Signal set exceeds its background.")
  for (scope in scopes) {
    observed <- count_metrics(observed_e, observed_p, scope)
    boot <- matrix(0, nrow = B, ncol = 2, dimnames = list(NULL, names(observed)))
    for (b in seq_len(B)) {
      draw_e <- sample(bg$EWAS, length(observed_e), replace = FALSE)
      draw_p <- sample(bg$PWAS, length(observed_p), replace = FALSE)
      boot[b, ] <- count_metrics(draw_e, draw_p, scope)
    }
    for (metric in names(observed)) {
      values <- boot[, metric]
      k <- k + 1L
      rows[[k]] <- data.table(
        background = background_name, database = scope, metric = metric,
        observed = as.numeric(observed[[metric]]), expected = mean(values),
        bootstrap_CI_low = unname(quantile(values, 0.025)), bootstrap_CI_high = unname(quantile(values, 0.975)),
        fold_change = ifelse(mean(values) > 0, observed[[metric]] / mean(values), NA_real_),
        P_one_sided = (1 + sum(values >= observed[[metric]])) / (B + 1L),
        bootstrap_replicates = B, n_EWAS_genes = length(observed_e), n_PWAS_genes = length(observed_p)
      )
    }
  }
}
result <- rbindlist(rows)
result[, FDR_BH := p.adjust(P_one_sided, method = "BH")]
setorder(result, background, database, metric)
fwrite(result, file.path(output_dir, "observed_expected_functional_comembership.csv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))