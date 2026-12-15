#!/usr/bin/env python3
# Render separate full-set and system-unique Figure 7E network panels.

from __future__ import annotations

import importlib.util
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
import networkx as nx
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(__file__).with_name("Figure7E_network_base.py")
spec = importlib.util.spec_from_file_location("functional_base", SOURCE)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Cannot load {SOURCE}")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def choose_label_position(
    centre: np.ndarray,
    radius: float,
    label: str,
    positions: dict[str, np.ndarray],
    occupied: list[tuple[float, float, float, float]],
) -> tuple[float, float, float, float]:
    lines = label.split("\n")
    width = 0.017 * max(len(line) for line in lines) + 0.045
    height = 0.065 * len(lines) + 0.040
    directions = [
        (0.0, 1.0), (0.76, 0.65), (-0.76, 0.65), (1.0, 0.0), (-1.0, 0.0),
        (0.62, -0.78), (-0.62, -0.78), (0.0, -1.0),
        (0.34, 0.94), (-0.34, 0.94), (0.94, 0.34), (-0.94, 0.34),
    ]
    candidates: list[tuple[float, float, float, float, float]] = []
    for dx, dy in directions:
        distance = radius + 0.102
        x, y = float(centre[0] + dx * distance), float(centre[1] + dy * distance)
        x0, x1, y0, y1 = x - width / 2, x + width / 2, y - height / 2, y + height / 2
        node_overlap = sum(x0 - 0.032 <= p[0] <= x1 + 0.032 and y0 - 0.032 <= p[1] <= y1 + 0.032 for p in positions.values())
        label_overlap = sum(not (x1 < ox0 or x0 > ox1 or y1 < oy0 or y0 > oy1) for ox0, ox1, oy0, oy1 in occupied)
        boundary = int(x0 < -1.28 or x1 > 1.28 or y0 < -1.22 or y1 > 1.25)
        candidates.append((10000 * node_overlap + 10000 * label_overlap + 1000 * boundary + distance, x, y, width, height))
    _, x, y, width, height = min(candidates, key=lambda item: item[0])
    return x, y, width, height


def draw_panel(ax: plt.Axes, system: str, variant: str, system_label: str, variant_label: str, edges: pd.DataFrame, node_info: pd.DataFrame, modules: pd.DataFrame, panel_index: int) -> list[dict[str, object]]:
    graph = base.compact_graph(system, variant, edges)
    membership = modules.loc[(modules.system.eq(system)) & (modules.variant.eq(variant))].copy()
    curated = membership.loc[:, ["module_id", "module_class", "n_genes", "functional_annotation"]].drop_duplicates("module_id").set_index("module_id")
    node_to_module = dict(zip(membership.gene_symbol, membership.module_id))
    module_sizes = {module: int(row.n_genes) for module, row in curated.iterrows()}
    module_class = curated.module_class.to_dict()
    positions, centres, raw_radii = base.grouped_layout(graph, node_to_module, module_sizes, seed=310 + panel_index * 31)
    radii: dict[str, float] = {}
    for module, centre in centres.items():
        members = [node for node in graph if node_to_module[node] == module]
        for node in members:
            positions[node] = centre + (positions[node] - centre) * 1.18
        radii[module] = raw_radii[module] * 1.18
    support = (
        node_info.loc[(node_info.entity_kind.eq("system")) & (node_info.entity_id.eq(system)) & (node_info.network_type.eq("STRING")) & (node_info.variant.eq(variant))]
        .groupby("gene_symbol")["omics_support"].agg(lambda x: "Both" if "Both" in set(x) or ({"PWAS", "EWAS"} <= set(x)) else sorted(set(x))[0]).to_dict()
    )

    for module, centre in centres.items():
        if module_class[module] == "micro":
            continue
        _, colour = base.MODULE_STYLE.get((system, variant, module), ("Functional\nmodule", "#7A8793"))
        ax.add_patch(Ellipse(tuple(centre), 2.38 * radii[module], 1.98 * radii[module], facecolor=colour, edgecolor=colour, lw=0.65, alpha=0.075, zorder=0))
    nx.draw_networkx_edges(graph, positions, ax=ax, edge_color="#AAB1BA", width=0.38, alpha=0.48)
    degrees = dict(graph.degree())
    for omics, marker in [("PWAS", "o"), ("EWAS", "D"), ("Both", "h")]:
        nodes = [node for node in graph if support.get(node, "PWAS") == omics]
        colours = [base.MICRO_COLOUR if module_class[node_to_module[node]] == "micro" else base.MODULE_STYLE.get((system, variant, node_to_module[node]), ("", "#7A8793"))[1] for node in nodes]
        sizes = [15 + 7.3 * np.sqrt(max(1, degrees[node])) for node in nodes]
        ax.scatter([positions[node][0] for node in nodes], [positions[node][1] for node in nodes], s=sizes, c=colours, marker=marker, edgecolors="#39424E", linewidths=0.32, zorder=3)

    labels: list[dict[str, object]] = []
    occupied: list[tuple[float, float, float, float]] = []
    for module in sorted(centres, key=lambda item: (-module_sizes[item], item)):
        if module_class[module] == "micro":
            continue
        label, colour = base.MODULE_STYLE.get((system, variant, module), ("Functional\nmodule", "#7A8793"))
        x, y, width, height = choose_label_position(centres[module], radii[module], label, positions, occupied)
        occupied.append((x - width / 2, x + width / 2, y - height / 2, y + height / 2))
        ax.text(x, y, label, ha="center", va="center", fontsize=6.2, color="#20252B", linespacing=0.92, zorder=6, bbox={"boxstyle": "round,pad=0.17", "facecolor": "white", "edgecolor": colour, "linewidth": 0.6, "alpha": 0.93})
        labels.append({"system": system, "variant": variant, "module_id": module, "display_label": label.replace("\n", " "), "colour": colour, "curated_annotation": curated.loc[module, "functional_annotation"]})
    ax.set(xlim=(-1.30, 1.30), ylim=(-1.25, 1.28), aspect="equal")
    ax.axis("off")
    ax.text(0.00, 1.050, system_label, transform=ax.transAxes, fontsize=8.4, fontweight="bold", ha="left", va="bottom")
    ax.text(0.00, 1.004, variant_label, transform=ax.transAxes, fontsize=6.9, color="#59616D", ha="left", va="bottom")
    ax.text(0.995, 1.004, f"{graph.number_of_nodes()} genes | {graph.number_of_edges()} STRING links", transform=ax.transAxes, fontsize=6.1, color="#59616D", ha="right", va="bottom")
    return labels


def render_variant(variant: str, display_name: str, edges: pd.DataFrame, node_info: pd.DataFrame, modules: pd.DataFrame) -> list[dict[str, object]]:
    panels = [item for item in base.PANELS if item[1] == variant]
    fig, axes = plt.subplots(1, 2, figsize=(7.20, 4.15), constrained_layout=False)
    fig.subplots_adjust(left=0.045, right=0.988, top=0.820, bottom=0.158, wspace=0.075)
    fig.text(0.045, 0.958, "E", fontsize=14, fontweight="bold", ha="left", va="top")
    fig.text(0.083, 0.958, f"Functional modules in system-level STRING networks — {display_name}", fontsize=10.0, fontweight="bold", ha="left", va="top")
    fig.text(0.083, 0.925, "Node colour: curated functional module; node shape: omics evidence. STRING v12.0, confidence score ≥0.700.", fontsize=6.3, color="#4E5661", ha="left", va="top")
    label_rows: list[dict[str, object]] = []
    for index, (system, _, system_label, variant_label) in enumerate(panels):
        label_rows.extend(draw_panel(axes[index], system, variant, system_label, variant_label, edges, node_info, modules, index))
    handles = [
        Line2D([0], [0], marker="o", color="none", label="PWAS protein", markerfacecolor="white", markeredgecolor="#39424E", markersize=5.9),
        Line2D([0], [0], marker="D", color="none", label="EWAS CpG", markerfacecolor="white", markeredgecolor="#39424E", markersize=5.5),
        Line2D([0], [0], marker="h", color="none", label="Both", markerfacecolor="white", markeredgecolor="#39424E", markersize=6.2),
        Line2D([0], [0], marker="o", color="none", label="Grey: 3-gene micro-module", markerfacecolor=base.MICRO_COLOUR, markeredgecolor="#39424E", markersize=5.9),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.065), ncol=4, frameon=False, fontsize=6.4, columnspacing=1.65, handletextpad=0.35)
    fig.text(0.045, 0.112, "Labels are automatically placed in module-adjacent open space; isolated genes and two-gene components are omitted.", fontsize=5.9, color="#4E5661", ha="left")
    stem = base.FIGURES / f"Figure7E_System_STRING_functional_modules_{variant.lower()}"
    for ext, kwargs in [(".pdf", {}), (".svg", {}), (".png", {"dpi": 600}), (".tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
        fig.savefig(stem.with_suffix(ext), bbox_inches="tight", pad_inches=0.02, **kwargs)
    plt.close(fig)
    return label_rows


def main() -> None:
    base.FIGURES.mkdir(parents=True, exist_ok=True)
    base.DATA.mkdir(parents=True, exist_ok=True)
    base.LOGS.mkdir(parents=True, exist_ok=True)
    edges = pd.read_csv(base.RESULTS / "11_network_edges_by_system.csv")
    node_info = pd.read_csv(base.RESULTS / "10_network_nodes_by_system.csv")
    summaries = pd.read_csv(base.RESULTS / "25_STRING_panel_module_summary_curated.csv")
    genes = pd.read_csv(base.RESULTS / "22_STRING_panel_module_genes.csv")
    modules = summaries.merge(genes[["system", "variant", "module_id", "gene_symbol"]], on=["system", "variant", "module_id"], how="left")
    plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    labels = render_variant("Full", "Full gene sets", edges, node_info, modules)
    labels.extend(render_variant("Unique", "System-unique gene sets", edges, node_info, modules))
    pd.DataFrame(labels).sort_values(["variant", "system", "module_id"]).to_csv(base.DATA / "Figure7E_functional_module_labels_split_used.csv", index=False)
    (base.LOGS / "plot_figure7E_functional_modules_split.log").write_text(
        "Rendered separate Full and system-unique functional-module panels from existing filtered STRING edges and curated annotations.\n"
        "No STRING query and no enrichment calculation was run.\n"
        "Labels are placed by local empty-space search; local module coordinates were expanded 18%.\n",
        encoding="utf-8",
    )
    print("Wrote separate Full and Unique Figure 7E functional-module figures.")


if __name__ == "__main__":
    main()
