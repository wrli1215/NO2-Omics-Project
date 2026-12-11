#!/usr/bin/env python3
"""Update staged resource-data metadata after Figure 2/3 demo substitution."""

import csv
from pathlib import Path


REPOSITORY = Path(__file__).resolve().parents[1]
RESOURCE_ROOT = REPOSITORY / "data" / "resource_data"

REPLACEMENTS = {
    "Figure2_short_manhattan_plot_data.csv.gz": (
        "Figure2_short_manhattan_demo.csv",
        "100-row demonstration subset of short-term CpG Manhattan coordinates and p values",
    ),
    "Figure2_mid_manhattan_plot_data.csv.gz": (
        "Figure2_mid_manhattan_demo.csv",
        "100-row demonstration subset of intermediate-term CpG Manhattan coordinates and p values",
    ),
    "Figure2_long_manhattan_plot_data.csv.gz": (
        "Figure2_long_manhattan_demo.csv",
        "100-row demonstration subset of long-term CpG Manhattan coordinates and p values",
    ),
    "SAPALDIA_validation_detail.csv": (
        "SAPALDIA_validation_detail_demo.csv",
        "100-row demonstration subset of replication effect comparison points",
    ),
    "all_combp_results.csv": (
        "all_combp_results_demo.csv",
        "100-row demonstration subset for DMR overlap and window-membership display",
    ),
    "no2_0m_Basic+PM2.5.csv": (
        "Figure3_short_pwas_volcano_demo.csv",
        "100-row demonstration subset of short-term PWAS volcano points",
    ),
    "no2_0y_Basic+PM2.5.csv": (
        "Figure3_mid_pwas_volcano_demo.csv",
        "100-row demonstration subset of intermediate-term PWAS volcano points",
    ),
    "no2_10ymean_Basic+PM2.5.csv": (
        "Figure3_long_pwas_volcano_demo.csv",
        "100-row demonstration subset of long-term PWAS volcano points",
    ),
    "Figure3_UKB_BasicCovar_validation_detail.csv": (
        "Figure3_UKB_validation_detail_demo.csv",
        "100-row demonstration subset of UKB replication scatter and support data",
    ),
    "Figure3_GenerationScotland_validation_detail.csv": (
        "Figure3_GenerationScotland_validation_detail_demo.csv",
        "100-row demonstration subset of Generation Scotland replication scatter and support data",
    ),
    "Figure3_CARDIA_validation_detail.csv": (
        "Figure3_CARDIA_validation_detail_demo.csv",
        "100-row demonstration subset of CARDIA replication scatter and support data",
    ),
}


def update_manifest() -> None:
    manifest = RESOURCE_ROOT / "resource_data_manifest.csv"
    with manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
        fields = list(rows[0])

    for row in rows:
        replacement = REPLACEMENTS.get(row["resource_file"])
        if replacement:
            row["resource_file"], row["direct_plotting_role"] = replacement
            row["release_route"] = "Code repository demo; full data on request"
        elif row["resource_file"] == "SAPALDIA_validation_summary.csv":
            row["direct_plotting_role"] = "Complete eight-row replication direction summary"

    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def update_readme() -> None:
    readme = RESOURCE_ROOT / "README.md"
    text = readme.read_text(encoding="utf-8")
    old_inventory = (
        "`resource_data_manifest.csv` is the authoritative inventory. Each file is mapped to its "
        "manuscript figure/panel and original local provenance. Figure 1 is a schematic and has no "
        "numerical plotting table. The three large Figure 2 Manhattan tables were reduced to the four "
        "columns that the renderer reads (`chr`, `pos`, `P.Value`, `IID`) and gzip-compressed; this "
        "removed unused model fields while preserving every plotted point."
    )
    new_inventory = (
        "`resource_data_manifest.csv` is the authoritative inventory. Each file is mapped to its "
        "manuscript figure/panel and original local provenance. Figure 1 is a schematic and has no "
        "numerical plotting table. Figure 2 and Figure 3 contain deterministic 100-row demonstration "
        "tables for every large plotting-data resource; the small eight-row SAPALDIA validation summary "
        "remains complete.\n\nComplete Figure 2 and Figure 3 result-level source data are available from "
        "the corresponding author upon reasonable request. The demonstrations support format inspection "
        "and code examples, but do not reproduce the published panels."
    )
    old_release = (
        "Small tables may be committed with the code repository after final privacy review. The Figure 2 "
        "gzip files are result-level resources but should be deposited with the source-data archive (e.g., "
        "Zenodo/Figshare) and referenced by DOI or Git LFS rather than added to ordinary Git history. No "
        "file in this directory is an individual-level dataset."
    )
    new_release = (
        "The supplied demonstration tables may be committed with the code repository after final privacy "
        "review. Complete Figure 2 and Figure 3 result-level tables should be retained in a controlled "
        "project archive and made available to editors/reviewers and to readers upon reasonable request, "
        "subject to data-governance requirements. No file in this directory is an individual-level dataset."
    )
    if old_inventory not in text or old_release not in text:
        raise RuntimeError("Expected README text was not found; refusing to make a partial update.")
    readme.write_text(text.replace(old_inventory, new_inventory).replace(old_release, new_release), encoding="utf-8")


if __name__ == "__main__":
    update_manifest()
    update_readme()
    print("Updated resource_data_manifest.csv and resource_data/README.md")
