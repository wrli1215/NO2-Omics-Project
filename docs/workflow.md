# Workflow

Run `Rscript code/run_demo.R` after installing the environment dependencies.  The runner creates synthetic inputs, fits small EWAS/PWAS limma models, creates temporal and enrichment summaries, and produces Figures 1-6 demonstration PDFs. Figure 7 is a standalone Python renderer because it uses `networkx`.

For production use, replace the demo paths with protected or archived result-level inputs, retain the exact model/covariate specification described in the manuscript, and write results to a new untracked directory. The production Figure 5 workflow uses preselected, frozen display terms; it does not rerun the term-selection procedure during plotting. The Figure 7 renderer uses supplied STRING-derived edges and does not query STRING during plotting.

The intended production order is:

1. EWAS and PWAS association models.
2. Temporal pattern harmonisation.
3. Functional enrichment using assay-specific measurable-gene backgrounds.
4. Cross-omics convergence summaries.
5. Disease/gene support and STRING-edge preparation.
6. Figure scripts.

