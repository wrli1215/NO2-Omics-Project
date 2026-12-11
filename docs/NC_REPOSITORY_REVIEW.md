# Nature Communications repository review

**Review date:** 2026-12-10  
**Scope:** `v2/manuscript-NC/GitHub` staging package only.  This is a code-and-source-resource review, not a re-analysis of scientific results.

## Overall decision

**Not yet ready for reviewer release or public GitHub publication.** The package has a sound folder structure, clear exclusions, direct plotting-resource tables, and script headers. However, it still lacks the exact portable final figure/analysis scripts, a tested R execution, a pinned computational environment, a licence, and an archived versioned DOI. These are material reproducibility requirements, not cosmetic improvements.

## Criteria and status

| Criterion | Status | Evidence / reviewer interpretation | Required action before release |
|---|---|---|---|
| Clear repository purpose and scope | Pass | Root README and package outline define the analysis boundary and exclude exploratory work. | Replace manuscript/DOI placeholders at submission. |
| Central custom code is supplied | Partial | Six main analysis modules and seven figure modules are present, but the current public scripts are compact portable reconstructions rather than the exact final production renderers. | Port and validate the accepted final Figure 1-7 scripts with relative paths. |
| Main figure inputs are supplied | Partial | `data/resource_data/` contains result-level inputs for Figures 2-7; Figure 1 is schematic-only. | Wire final public scripts to these tables and deposit the large Figure 2 resources separately. |
| Raw and individual-level data excluded | Provisional pass | No raw assay formats were found; header scan found no participant-level identifier fields in the resource tables. | Obtain data-steward confirmation before release. |
| One-command reproducibility | Fail | `code/run_demo.R` exists, but it uses synthetic demonstration data and has not been run in this environment because `Rscript` is unavailable. | Run in a clean R environment; save a successful log and output manifest. |
| Environment can be recreated | Partial | R/Python package lists are present. | Produce `renv.lock` (and pinned Python environment) from the final run; record exact R/Python versions. |
| Inputs, outputs, and figure provenance are traceable | Partial | Figure-code map, resource manifest, and SHA-256 inventory are supplied. | Update local source paths to permanent public URLs/DOIs at release. |
| Licence and reuse terms are explicit | Fail | `LICENSE_NOTICE.md` is intentionally only a placeholder. | Obtain author/institution approval and add an OSI-approved licence. |
| Persistent code version / DOI | Fail | No Git release, Zenodo record, or citation metadata exists yet. | Tag the accepted code, archive it in Zenodo/Code Ocean, add DOI and `CITATION.cff`. |
| Documentation for source data | Partial | A main-figure table manifest and row/column/hash inventory are present. | Deposit the source-resource archive, add its DOI, and include it in Data availability. |
| Automated testing / visual regression | Fail | Figure 7 Python syntax and rendering were checked; no R test or figure-comparison checks are retained. | Add a minimal smoke test and a final output checksum/visual review log. |

## Resource-data completeness

The resource package deliberately retains only final result-level tables that a renderer reads directly:

- Figure 2: three complete CpG Manhattan coordinate/p-value tables reduced to four required columns, two SAPALDIA replication tables, and the DMR display table.
- Figure 3: three PWAS volcano tables and three replication-detail tables.
- Figure 4: persistent-concordant signal table and the two top-20 forest tables. Supplementary-only distribution tables are excluded.
- Figure 5: the two immutable selected-term tables. Selection audits and candidate tables are excluded.
- Figure 6: five result-level tables that drive the main panels.
- Figure 7: STRING system nodes, edges, curated module summaries, and module-gene assignments.

See `data/resource_data/resource_data_manifest.csv` and `resource_data_inventory.csv` for exact provenance, dimensions, columns, and checksums.

## Nature Communications alignment

Nature Communications requires that central custom code be available to editors/reviewers and that the manuscript's Code availability statement describe access, licence, and restrictions. It also requires transparent access conditions for the minimum data needed to interpret, verify, and extend the work. The journal recommends a DOI-minting archive for the code and requests numerical source data underlying figures where applicable.

Policy references: [Nature Communications reporting standards](https://www.nature.com/ncomms/editorial-policies/reporting-standards), [Nature Communications submission guidance](https://www.nature.com/ncomms/submit/how-to-submit), and [Nature Communications policy guide](https://support.nature.com/en/support/solutions/articles/6000277152-policy-guide).

