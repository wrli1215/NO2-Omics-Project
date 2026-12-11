#!/usr/bin/env python3
"""Create upload-safe 100-row Figure 2/3 plotting-data demonstrations.

This local staging helper reads only the currently staged resource tables and
writes new ``*_demo.csv`` files beside them. It does not modify any original
analysis results. The full staged tables are removed separately only after the
new demonstrations have been checked.
"""

from pathlib import Path

import numpy as np
import pandas as pd


REPOSITORY = Path(__file__).resolve().parents[1]
RESOURCE_ROOT = REPOSITORY / "data" / "resource_data"
N_DEMO_ROWS = 100


def select_demo_rows(table: pd.DataFrame, p_column: str | None = None) -> pd.DataFrame:
    """Return 100 deterministic rows, retaining the most significant entries."""
    if len(table) <= N_DEMO_ROWS:
        return table.copy()

    top = table.iloc[0:0]
    if p_column and p_column in table.columns:
        p_values = pd.to_numeric(table[p_column], errors="coerce")
        top = table.assign(_demo_p_value=p_values).nsmallest(10, "_demo_p_value")
        top = top.drop(columns="_demo_p_value")

    remainder = table.drop(index=top.index)
    required = N_DEMO_ROWS - len(top)
    positions = np.linspace(0, len(remainder) - 1, required, dtype=int)
    representative = remainder.iloc[positions]
    return pd.concat([top, representative], ignore_index=True)


def write_demo(figure_dir: str, source_name: str, demo_name: str, p_column: str | None) -> None:
    source = RESOURCE_ROOT / figure_dir / source_name
    destination = RESOURCE_ROOT / figure_dir / demo_name
    table = pd.read_csv(source, low_memory=False)
    demo = select_demo_rows(table, p_column=p_column)
    if len(demo) != N_DEMO_ROWS:
        raise RuntimeError(f"{source.name}: expected {N_DEMO_ROWS} rows, observed {len(demo)}")
    demo.to_csv(destination, index=False)
    print(f"Created {destination.name}: {len(demo)} rows x {len(demo.columns)} columns")


def main() -> None:
    figure2_tables = [
        ("Figure2_short_manhattan_plot_data.csv.gz", "Figure2_short_manhattan_demo.csv", "P.Value"),
        ("Figure2_mid_manhattan_plot_data.csv.gz", "Figure2_mid_manhattan_demo.csv", "P.Value"),
        ("Figure2_long_manhattan_plot_data.csv.gz", "Figure2_long_manhattan_demo.csv", "P.Value"),
        ("all_combp_results.csv", "all_combp_results_demo.csv", "sidak"),
        ("SAPALDIA_validation_detail.csv", "SAPALDIA_validation_detail_demo.csv", None),
    ]
    figure3_tables = [
        ("no2_0m_Basic+PM2.5.csv", "Figure3_short_pwas_volcano_demo.csv", "P.Value"),
        ("no2_0y_Basic+PM2.5.csv", "Figure3_mid_pwas_volcano_demo.csv", "P.Value"),
        ("no2_10ymean_Basic+PM2.5.csv", "Figure3_long_pwas_volcano_demo.csv", "P.Value"),
        ("Figure3_UKB_BasicCovar_validation_detail.csv", "Figure3_UKB_validation_detail_demo.csv", "discovery_p"),
        ("Figure3_GenerationScotland_validation_detail.csv", "Figure3_GenerationScotland_validation_detail_demo.csv", "discovery_p"),
        ("Figure3_CARDIA_validation_detail.csv", "Figure3_CARDIA_validation_detail_demo.csv", "discovery_p"),
    ]

    for source, destination, p_column in figure2_tables:
        write_demo("Figure02", source, destination, p_column)
    for source, destination, p_column in figure3_tables:
        write_demo("Figure03", source, destination, p_column)


if __name__ == "__main__":
    main()
