# Software environment

The source-analysis directory documented R 4.3.1 as the runtime used for the final analysis workflow. The original source scripts identify limma and the Bioconductor annotation packages but do not preserve an authoritative package lockfile for every historical run. This repository therefore provides package names rather than invented exact versions.

The staging repository was syntax-checked with the locally available R 4.3.1 runtime and Python 3.14 interpreter where dependencies were available. Controlled-data association-model execution and complete end-to-end regeneration were not performed because the required NSPT inputs are not distributed here.

MSigDB gene sets were obtained through `msigdbr` (v26.1.0; MSigDB v2026.1.Hs) in the finalized functional-enrichment workflow. STRING v12.0 was used for the supplied system-network resource tables.