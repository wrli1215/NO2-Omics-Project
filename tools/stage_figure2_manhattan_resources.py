#!/usr/bin/env python3
"""Stage compact, result-level Figure 2 Manhattan resources.

Keeps only the four columns directly read by the manuscript plotting function
(`chr`, `pos`, `P.Value`, `IID`) and writes gzip-compressed CSVs. This excludes
effect-size and model-intermediate fields; it never accesses individual data.
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT.parent / "Figure2-NC" / "data"
DESTINATION = ROOT / "data" / "resource_data" / "Figure02"
FILES = {"no2_0m.txt": "Figure2_short_manhattan_plot_data.csv.gz", "no2_0y.txt": "Figure2_mid_manhattan_plot_data.csv.gz", "no2_10ymean.txt": "Figure2_long_manhattan_plot_data.csv.gz"}
KEEP = ("chr", "pos", "P.Value", "IID")


def main() -> None:
    DESTINATION.mkdir(parents=True, exist_ok=True)
    for source_name, destination_name in FILES.items():
        with (SOURCE / source_name).open("r", newline="", encoding="utf-8") as source, gzip.open(DESTINATION / destination_name, "wt", newline="", encoding="utf-8") as destination:
            reader = csv.DictReader(source, delimiter=" ")
            writer = csv.DictWriter(destination, fieldnames=KEEP)
            writer.writeheader()
            for row in reader:
                writer.writerow({field: row[field] for field in KEEP})


if __name__ == "__main__":
    main()
