# GitHub release package outline

## Purpose

This folder stages the public, manuscript-specific code repository for the NO2 EWAS + PWAS Nature Communications submission.  It will contain only the principal analyses represented in Figures 1-7 and their figure-generation code.  It is deliberately separate from the working analysis directories, which contain drafts, exploratory analyses, intermediate files, and participant-level inputs that must not be uploaded.

## Design principles learned from comparable Nature Communications repositories

Three relevant public repositories were reviewed before curation:

1. **Gadd et al.** grouped an epigenome-/phenome-wide association study into analysis domains (`MWAS`, `PheWAS`) and an `Interpretation` directory, with a short root README.
2. **Suhre et al.** separated application assets, network resources, and reproducible local execution instructions, while pointing readers to the external data archive.
3. **Yang et al.** separated core association analysis (`GWAS`) from figure scripts (`plotting`).

The present package combines these useful features, but keeps a simpler, manuscript-centred structure: numbered primary analyses, one plotting script per main figure, documented demo inputs, a single demo runner, and no restricted data.

## Planned public repository structure

```text
NO2-EWAS-PWAS/
├── README.md                         # study summary, quick start and figure-to-code map
├── LICENSE_NOTICE.md                 # author-selected licence required before public release
├── .gitignore                        # blocks raw/restricted data and rendered large files
├── environment/
�?  ├── R_packages.txt                # R package/version manifest
�?  └── python_requirements.txt       # Python package/version manifest
├── code/
�?  ├── analysis/
�?  �?  ├── 01_ewas_association.R
�?  �?  ├── 02_pwas_association.R
�?  �?  ├── 03_temporal_patterns.R
�?  �?  ├── 04_functional_enrichment.R
�?  �?  ├── 05_crossomics_convergence.R
�?  �?  └── 05_disease_network_prep.R
�?  ├── figures/
�?  �?  ├── plot_figure1.R ... plot_figure6.R
�?  �?  └── plot_figure7.py
�?  └── run_demo.R                    # runs the small, non-identifiable demonstration workflow
├── data/
�?  ├── demo/                         # small plotting and method-input examples only
�?  └── README.md                     # data access, provenance and column dictionary links
├── results/
�?  └── README.md                     # generated locally; not committed
└── docs/
    ├── workflow.md                   # ordered workflow and dependencies
    ├── figure_code_map.md            # final source to public-script mapping
    └── release_checklist.md          # privacy, paths, licences, and Zenodo checks
```

## Content to include

| Module | Scope retained for the public release | Main figures |
|---|---|---|
| EWAS association | Limma association-model template, multiple-testing summaries, and Figure 2 plotting inputs | 2 |
| PWAS association | Limma association-model template and replication/temporal result summaries | 3-4 |
| Temporal patterns | Harmonised short-, mid-, and long-term effect summaries | 4 |
| Functional enrichment | Assay-specific measurable-gene backgrounds, hypergeometric enrichment, BH adjustment, and frozen selected-term plotting tables | 5 |
| Cross-omics convergence | Same-gene and functional co-membership summary workflow | 6 |
| Disease/network analysis | Disease-gene support table preparation and STRING-ready network/functional-module plotting from supplied edge tables | 7 |
| Figure production | Compact manuscript plotting code for Figures 1-7 using the released demonstration tables | 1-7 |

## Content excluded

- Participant-level methylation, proteomics, phenotype, covariate, genotype, and linkage data.
- API credentials, STRING web-session material, locally installed fonts, personal paths, and machine-specific settings.
- Draft, superseded, exploratory, sensitivity-only, and obsolete figure scripts.
- Large intermediate matrices and full external annotation databases.  Public source/version links will be documented instead.
- Supplementary-only analyses except where a small summary table is needed to reproduce a main-figure panel.

## Demonstration-data policy

`data/demo/` will contain small, non-identifiable example tables.  It will be sufficient to execute every public plotting script and to illustrate the main analysis interfaces, but it will not reproduce the study's exact cohort-level statistics.  The README will clearly distinguish these demo inputs from the publication source-data archive and from any controlled-access individual-level data.

## Curation order

1. Create portable, documented analysis and plotting scripts with relative paths.
2. Stage minimal demo data for the retained figures/analysis interfaces.
3. Add package manifests, workflow documentation, and a single `run_demo.R` entry point.
4. Run the demo workflow in a clean output directory and check that no absolute paths, confidential data, or untracked dependencies remain.
5. Before public release, select the licence, replace author/DOI placeholders, archive the exact tagged version in Zenodo, and update the manuscript's Code availability statement.

## Original-code provenance selected for curation

The primary candidates are: `v2/Figure1/code/01_plot_figure1.R`; `v2/Figure2/code/figure2_plot.R`; `v2/Figure3/code/01_prepare_figure3_data.R` and `02_plot_figure3_main_and_supp.R`; `v2/Figure4/code/00_prepare_figure4_data.R` and `01_plot_figure4.R`; `v2/Figure5/code/01_plot_Figure5_main_and_supplement.R` plus the final NC Figure 5 renderer; `v2/Figure6/code/01_run_analysis.R` and `02_plot_figure6.R`; and the final Figure 7 disease-system network scripts under `v2/manuscript-NC/Figure7-NC/disease_specific_network_v2/code/`.  These will be simplified and re-authored as portable public scripts; their original files will not be uploaded wholesale.
