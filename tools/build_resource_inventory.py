#!/usr/bin/env python3
"""Create a provenance inventory for main-figure plotting resource tables.

The script records only filename-level metadata, row/column counts, headers, byte size,
and SHA-256 hashes. It does not modify the source results or access raw study data.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESOURCE = ROOT / "data" / "resource_data"
OUT = RESOURCE / "resource_data_inventory.csv"


def open_text(path: Path):
    return gzip.open(path, "rt", newline="", encoding="utf-8") if path.suffix == ".gz" else path.open("r", newline="", encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    rows = []
    for figure_dir in sorted(path for path in RESOURCE.iterdir() if path.is_dir() and path.name.startswith("Figure")):
        for path in sorted(figure_dir.glob("*.csv*")):
            with open_text(path) as handle:
                reader = csv.reader(handle)
                header = next(reader)
                row_count = sum(1 for _ in reader)
            rows.append({
                "figure": figure_dir.name,
                "file": path.name,
                "bytes": path.stat().st_size,
                "n_rows": row_count,
                "n_columns": len(header),
                "columns": " | ".join(header),
                "sha256": sha256(path),
            })
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["figure", "file"])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
