# Epigenomic and proteomic responses to nitrogen dioxide

*Epigenomic and proteomic responses to nitrogen dioxide converge on disease-relevant molecular programs across exposure timescales*.

This repository contains the final manuscript analysis and figure code. It is intentionally code-led: participant-level data, exposure histories, covariates, molecular matrices, complete association statistics and complete figure-resource tables are not distributed here.

## Overview

We evaluated associations of residential nitrogen dioxide (NO2) exposure with blood DNA methylation and plasma proteins across three prespecified exposure windows, then integrated temporal patterns, functional enrichment, cross-omics functional co-membership, and disease-linked molecular networks.

The final analysis definitions are:

- **Exposure windows:** 1 month (no2_0m), 12 months (no2_0y) and 10 years (no2_10y) before biospecimen collection; termed short-, mid- and long-term exposure.
- **Primary association models:** limma linear models with empirical-Bayes moderation. Each window is adjusted for the corresponding PM2.5 metric, age, sex, BMI, smoking status, smoking pack-years, sampling batch, recruitment region and genetic PCs 1-10. EWAS additionally adjusts for estimated B-cell, NK-cell, CD4 T-cell, CD8 T-cell and monocyte proportions.
- **Association thresholds:** EWAS, P < 5e-8; PWAS, Benjamini-Hochberg FDR < 0.05 and |logFC| >= 0.01 after log2 transformation of protein abundance.
- **Functional analysis:** GO, KEGG and Reactome gene sets; upper-tail hypergeometric tests with Benjamini-Hochberg correction. A same-window shared term has nominal P < 0.05 in EWAS and PWAS in at least one common exposure window.
- **Disease-system networks:** STRING v12.0, *Homo sapiens*, combined score >= 0.700, no added interactors. System-unique genes are assigned to one included disease system only.

## Demo data and data access

demo/ provides small, reproducibly sampled extracts of genuine input and intermediate tables. They show the expected orientation, column names, identifiers and value types; sample identifiers are irreversibly replaced with demo_###. The demos are **not** sufficient to reproduce study results or to run the association models end-to-end.

The repository does not contain controlled participant-level data or complete analytical resources. Use the examples to prepare approved study data with the schemas described in [data/README.md](data/README.md). Access to full data is governed by the study's data-access and ethics procedures.

## Software

The workflows are written in R and Python. Install the packages listed in environment/R_packages.txt and environment/python_requirements.txt. The figure scripts also require a graphics device capable of PDF/SVG output.

Exact package versions used for individual completed analyses are recorded in corresponding local sessionInfo.txt outputs; the package lists are deliberately not presented as a lockfile.

## Running the analysis code

1. Clone the repository and set its location as NO2_OMICS_ROOT.
2. Prepare an approved controlled-data directory using the input contract in [data/README.md](data/README.md).
3. Set the module-specific environment variables, for example:

~~~powershell
$env:NO2_OMICS_ROOT = "C:/path/to/NO2-Omics-Project"
$env:NO2_OMICS_CONTROLLED_DATA = "D:/approved/controlled_data"
$env:NO2_OMICS_OUTPUT_DIR = "results/EWAS"
Rscript code/analysis/01_EWAS_main_model.R
~~~

The principal scripts fail early when mandatory inputs are absent, including the corresponding-window PM2.5 covariate. Figure scripts require approved derived inputs through explicit NO2_OMICS_FIGURE*_DATA_DIR environment variables. They do not retrieve, fabricate or substitute restricted data.

## Analysis map

| Module | Main scripts | Purpose |
|---|---|---|
| Association analysis | 01_EWAS_main_model.R; 02_PWAS_main_model.R | PM2.5-adjusted EWAS and PWAS across the three NO2 windows. |
| Temporal comparison | 03_standardize_temporal_effects.R | IQR/SD standardization of association estimates for temporal comparisons. |
| Functional enrichment | 04_functional_enrichment.R | Enrichment testing, same-window shared terms and Figure 5 display-term selection. |
| Functional co-membership | 05_functional_comembership.R | Observed-versus-expected cross-omics pathway co-membership bootstrap analysis. |
| Disease linkage | 06_pathway_disease_mapping.R | Aggregation of approved molecular disease annotations with pathway membership. |
| Figures | code/figures/ | Rendering of selected manuscript figures from approved derived inputs. |

## Reproducibility notes

- The manuscript-to-code alignment review is documented in [docs/METHODS_CODE_CONSISTENCY_AUDIT_20261214.md](docs/METHODS_CODE_CONSISTENCY_AUDIT_20261214.md).
- The final repository review is documented in [docs/CODE_REVIEW_20261215.md](docs/CODE_REVIEW_20261215.md).
- Long-term NO2 is consistently named no2_10y.
- This repository implements the final manuscript specifications and is not intended to reproduce exploratory or superseded analyses.

## Citation

A DOI and formal citation will be added to the release record.

## License

The source code is released under the [MIT License](LICENSE). Data-access restrictions and third-party resource licences remain applicable and are not altered by this code licence.

## Contact

For questions about code, controlled-data access or additional materials, please contact the corresponding author listed in the manuscript.
