# NO2 EWAS + PWAS

Code for the primary analyses and main-figure visualisations in the Nature Communications submission on long-term and short-term nitrogen dioxide exposure, blood DNA methylation, and plasma proteins.

## What this repository contains

The repository is intentionally limited to the manuscript's main analytical chain: EWAS and PWAS association models, temporal-pattern summaries, functional enrichment, cross-omics convergence, disease/gene-network preparation, and Figures 1-7.  Each script begins with a short statement of purpose, inputs, outputs, and the corresponding manuscript figure.

The original study used protected participant-level data. Those data are **not** included. `data/demo/` holds small, deterministic, non-identifiable demonstration inputs so that the workflow and plots can be inspected without data-access approval. The demonstration outputs are illustrative and must not be used as study results.

## Quick start

1. Install the R and Python dependencies listed in `environment/`.
2. From the repository root, run `Rscript code/run_demo.R`.
3. Inspect example outputs in `results/demo/`.

For the analysis order, source-code provenance, data policy, and pre-release checks, see `docs/workflow.md`, `docs/figure_code_map.md`, and `docs/release_checklist.md`.

## Data access and release notes

Before public release, replace the placeholders for the manuscript DOI, data-access procedure, authors, and licence.  The exact tagged release should be archived in Zenodo and cited in the manuscript's Code availability statement.

