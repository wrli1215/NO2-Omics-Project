#!/usr/bin/env Rscript
# Purpose: run the complete non-identifiable demonstration workflow for Figures 1-7.
# Inputs: none; this script creates demo inputs with a fixed seed. Outputs: results/demo/.
# Run from repository root: Rscript code/run_demo.R

root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1], mustWork = FALSE)), ".."), winslash = "/", mustWork = FALSE)
if (!dir.exists(root)) root <- normalizePath(getwd(), winslash = "/")
source(file.path(root, "code", "analysis", "00_make_demo_data.R"))
source(file.path(root, "code", "analysis", "01_association_models.R"))
source(file.path(root, "code", "analysis", "02_temporal_patterns.R"))
source(file.path(root, "code", "analysis", "03_functional_enrichment.R"))
source(file.path(root, "code", "analysis", "04_crossomics_convergence.R"))
source(file.path(root, "code", "figures", "plot_figure1.R"))
source(file.path(root, "code", "figures", "plot_figure2.R"))
source(file.path(root, "code", "figures", "plot_figure3.R"))
source(file.path(root, "code", "figures", "plot_figure4.R"))
source(file.path(root, "code", "figures", "plot_figure5.R"))
source(file.path(root, "code", "figures", "plot_figure6.R"))

write_demo_inputs(root)
assoc <- run_demo_associations(root)
out <- file.path(root, "results", "demo")
demo <- file.path(root, "data", "demo")
windows <- lapply(c("Short", "Mid", "Long"), function(w) {
  x <- assoc$ewas
  x$window <- w
  x$beta <- x$beta + c(Short = 0.03, Mid = 0, Long = -0.02)[[w]]
  x
})
temporal <- summarise_temporal_patterns(windows)
enrichment <- run_overrepresentation(read.csv(file.path(demo, "enrichment_terms_demo.csv")), query_size = 20)
write.csv(temporal, file.path(out, "temporal_patterns_demo.csv"), row.names = FALSE)
write.csv(enrichment, file.path(out, "enrichment_demo.csv"), row.names = FALSE)
write.csv(summarise_crossomics_convergence(read.csv(file.path(demo, "crossomics_demo.csv"))), file.path(out, "crossomics_summary_demo.csv"), row.names = FALSE)

plot_figure1(file.path(out, "Figure1_demo.pdf"))
plot_figure2(file.path(out, "ewas_associations_demo.csv"), file.path(out, "Figure2_demo.pdf"))
plot_figure3(file.path(out, "pwas_associations_demo.csv"), file.path(out, "Figure3_demo.pdf"))
plot_figure4(temporal, file.path(out, "Figure4_demo.pdf"))
plot_figure5(enrichment, file.path(out, "Figure5_demo.pdf"))
plot_figure6(file.path(demo, "crossomics_demo.csv"), file.path(out, "Figure6_demo.pdf"))

python <- Sys.which("python")
if (nzchar(python)) {
  system2(python, c(file.path(root, "code", "figures", "plot_figure7.py"), file.path(demo, "network_nodes_demo.csv"), file.path(demo, "network_edges_demo.csv"), file.path(out, "Figure7_demo.pdf")))
} else message("Figure 7 demo requires Python with pandas, networkx, and matplotlib; see environment/python_requirements.txt.")
message("Demo workflow completed: ", out)

