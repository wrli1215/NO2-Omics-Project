#!/usr/bin/env Rscript
# Aggregate approved pathway and disease annotations into Figure 7 links.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/")) else normalizePath(getwd(), winslash = "/")
source(file.path(script_dir, "06_disease_config.R"))

membership <- read_input("pathway_membership")
ewas <- read_input("ewas_annotations")
pwas <- read_input("pwas_annotations")

membership_db <- first_col(membership, c("database", "pathway_database"))
membership_id <- first_col(membership, c("term_id", "pathway_id", "pathway_ID"))
membership_name <- first_col(membership, c("term_name", "pathway_name"))
membership_gene <- first_col(membership, c("gene_symbol", "gene", "mapped_gene"))
module_col <- intersect(c("functional_module", "functional_cluster"), names(membership))[1]

as_disease_table <- function(dt, omics) {
  disease_col <- first_col(dt, c("disease", "standardized_disease"))
  category_col <- first_col(dt, c("disease_category", "broad_category"))
  gene_col <- first_col(dt, c("gene", "mapped_gene", "gene_symbol"))
  signal_col <- first_col(dt, if (omics == "EWAS") c("CpG", "CpG_ID", "signal_id") else c("protein", "protein_id", "signal_id"))
  out <- data.table(
    disease = clean_id(dt[[disease_col]]),
    disease_category = clean_id(dt[[category_col]]),
    gene = toupper(clean_id(dt[[gene_col]])),
    omics = omics,
    molecular_feature = clean_id(dt[[signal_col]])
  )
  reportable_disease_filter(out, "disease", "disease_category")
}

pathways <- data.table(
  pathway_database = clean_id(membership[[membership_db]]),
  pathway_ID = clean_id(membership[[membership_id]]),
  pathway_name = clean_id(membership[[membership_name]]),
  functional_module = if (is.na(module_col)) NA_character_ else clean_id(membership[[module_col]]),
  gene = toupper(clean_id(membership[[membership_gene]]))
)
disease_genes <- rbindlist(list(as_disease_table(ewas, "EWAS"), as_disease_table(pwas, "PWAS")))
links <- merge(unique(pathways[!is.na(gene) & gene != ""]), unique(disease_genes[!is.na(gene) & gene != ""]), by = "gene", allow.cartesian = TRUE)
if (!nrow(links)) stop("No overlapping gene symbols between approved pathway and disease annotations.")

result <- links[, .(
  EWAS_CpGs = paste(sort(unique(molecular_feature[omics == "EWAS"])), collapse = ";"),
  EWAS_genes = paste(sort(unique(gene[omics == "EWAS"])), collapse = ";"),
  PWAS_proteins = paste(sort(unique(molecular_feature[omics == "PWAS"])), collapse = ";"),
  PWAS_genes = paste(sort(unique(gene[omics == "PWAS"])), collapse = ";"),
  n_EWAS = uniqueN(gene[omics == "EWAS"]),
  n_PWAS = uniqueN(gene[omics == "PWAS"]),
  n_unique_genes = uniqueN(gene)
), by = .(pathway_database, pathway_ID, pathway_name, functional_module, disease, disease_category)]
result[, both_omics_support := n_EWAS > 0 & n_PWAS > 0]
setorder(result, disease_category, disease, -n_unique_genes, pathway_database, pathway_name)
write_csv(result, "pathway_disease_mapping_full.csv")
write_csv(result[n_unique_genes >= 2], "pathway_disease_links_min2genes.csv")