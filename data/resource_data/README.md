# Main-figure plotting resources

This directory contains only result-level tables read directly by the final main-figure rendering workflows. It excludes participant-level data, raw assay matrices, model objects, selection audits, draft layouts, and supplementary-only inputs.

`resource_data_manifest.csv` is the authoritative inventory. Each file is mapped to its manuscript figure/panel and original local provenance. Figure 1 is a schematic and has no numerical plotting table. Figure 2 and Figure 3 contain deterministic 100-row demonstration tables for every large plotting-data resource; the small eight-row SAPALDIA validation summary remains complete.

Complete Figure 2 and Figure 3 result-level source data are available from the corresponding author upon reasonable request. The demonstrations support format inspection and code examples, but do not reproduce the published panels.

## Release rule

The supplied demonstration tables may be committed with the code repository after final privacy review. Complete Figure 2 and Figure 3 result-level tables should be retained in a controlled project archive and made available to editors/reviewers and to readers upon reasonable request, subject to data-governance requirements. No file in this directory is an individual-level dataset.

## Required review before release

1. Verify that every staged table corresponds to the accepted final figure version.
2. Check identifiers, dates, and cohort-specific access restrictions with the study data steward.
3. Replace local provenance paths in the manifest with the public archive DOI/URL at release.
4. Add the resource-data archive citation to the manuscript Data availability statement.

