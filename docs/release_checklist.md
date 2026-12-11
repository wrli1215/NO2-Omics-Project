# Pre-release checklist

- [ ] Confirm authors, repository URL, manuscript DOI/preprint, and data-access contact in `README.md`.
- [ ] Choose an institutional/public licence and replace `LICENSE_NOTICE.md` with the approved licence text.
- [ ] Add an archival release to Zenodo and record the versioned DOI.
- [ ] Confirm no participant IDs, dates, free text, raw omics matrices, credentials, or local absolute paths remain (`rg -n "[A-Za-z]:/|participant|token|password"`).
- [ ] Confirm all input files used by each public figure are either in `data/demo/` or explicitly linked to an approved public archive.
- [ ] Run `Rscript code/run_demo.R` in a clean clone; run the Figure 7 Python command below.
- [ ] Check that all scripts include the four-line header, outputs are generated with relative paths, and required packages are documented.

Figure 7 command:

```bash
python code/figures/plot_figure7.py data/demo/network_nodes_demo.csv data/demo/network_edges_demo.csv results/demo/Figure7_demo.pdf
```

