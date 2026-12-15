#!/usr/bin/env python3
# Render compact system-unique Figure 7E network panels with legends.

from __future__ import annotations

import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, Polygon
import networkx as nx
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


base = load_module("module_base", Path(__file__).with_name("Figure7E_network_base.py"))
split = load_module("module_split", Path(__file__).with_name("Figure7E_network_split.py"))
THEME_COLOUR = {"Respiratory": "#517FA4", "Cardiovascular/cerebrovascular": "#B56570"}
SYSTEM_TITLE = {"Respiratory": "Respiratory system", "Cardiovascular/cerebrovascular": "Cardiovascular/cerebrovascular system"}


def add_system_icon(ax: plt.Axes, system: str) -> None:
    colour, tr = THEME_COLOUR[system], ax.transAxes
    if system == "Respiratory":
        for x in (0.020, 0.045):
            ax.add_patch(Ellipse((x, 1.055), 0.022, 0.040, facecolor="none", edgecolor=colour, lw=1.0, transform=tr, clip_on=False))
        ax.plot([0.0325, 0.0325], [1.072, 1.094], color=colour, lw=1.0, transform=tr, clip_on=False)
        ax.plot([0.0325, 0.022], [1.078, 1.067], color=colour, lw=0.9, transform=tr, clip_on=False)
        ax.plot([0.0325, 0.043], [1.078, 1.067], color=colour, lw=0.9, transform=tr, clip_on=False)
    else:
        ax.add_patch(Circle((0.022, 1.069), 0.012, facecolor=colour, edgecolor=colour, lw=0.4, transform=tr, clip_on=False))
        ax.add_patch(Circle((0.042, 1.069), 0.012, facecolor=colour, edgecolor=colour, lw=0.4, transform=tr, clip_on=False))
        ax.add_patch(Polygon([(0.010, 1.067), (0.054, 1.067), (0.032, 1.032)], closed=True, facecolor=colour, edgecolor=colour, lw=0.4, transform=tr, clip_on=False))


def compact_nonoverlapping_layout(graph: nx.Graph, node_to_module: dict[str, str], module_sizes: dict[str, int], seed: int):
    raw_pos, raw_centres, raw_radii = base.grouped_layout(graph, node_to_module, module_sizes, seed=seed)
    centres = {m: np.asarray(c, dtype=float) * 0.82 for m, c in raw_centres.items()}
    radii = {m: raw_radii[m] * 1.33 for m in raw_radii}
    modules = sorted(centres, key=lambda m: (-module_sizes[m], m))
    for _ in range(420):
        shift = {m: np.zeros(2) for m in modules}
        for i, first in enumerate(modules):
            for second in modules[i + 1:]:
                delta = centres[second] - centres[first]
                distance = float(np.linalg.norm(delta))
                direction = delta / distance if distance > 1e-9 else np.array([1.0, 0.0])
                separation = 1.17 * (radii[first] + radii[second]) + 0.042
                if distance < separation:
                    push = (separation - distance) * 0.028 * direction
                    shift[first] -= push
                    shift[second] += push
        for m in modules:
            centres[m] += shift[m]
    positions = {node: centres[node_to_module[node]] + (old - raw_centres[node_to_module[node]]) * 1.33 for node, old in raw_pos.items()}
    return positions, centres, radii


def draw_panel(ax: plt.Axes, system: str, edges: pd.DataFrame, nodes: pd.DataFrame, modules: pd.DataFrame, index: int) -> list[tuple[str, str]]:
    graph = base.compact_graph(system, "Unique", edges)
    membership = modules.loc[(modules.system.eq(system)) & (modules.variant.eq("Unique"))].copy()
    curated = membership.loc[:, ["module_id", "module_class", "n_genes"]].drop_duplicates("module_id").set_index("module_id")
    node_to_module = dict(zip(membership.gene_symbol, membership.module_id))
    module_sizes = {m: int(row.n_genes) for m, row in curated.iterrows()}
    module_class = curated.module_class.to_dict()
    positions, centres, radii = compact_nonoverlapping_layout(graph, node_to_module, module_sizes, seed=911 + index * 43)
    support = (nodes.loc[(nodes.entity_kind.eq("system")) & (nodes.entity_id.eq(system)) & (nodes.network_type.eq("STRING")) & (nodes.variant.eq("Unique"))]
               .groupby("gene_symbol")["omics_support"].agg(lambda x: "Both" if "Both" in set(x) or ({"PWAS", "EWAS"} <= set(x)) else sorted(set(x))[0]).to_dict())
    colour_items: list[tuple[str, str]] = []
    for module, centre in centres.items():
        if module_class[module] == "micro":
            continue
        _, colour = base.MODULE_STYLE[(system, "Unique", module)]
        ax.add_patch(Ellipse(tuple(centre), 2.30 * radii[module], 1.90 * radii[module], facecolor=colour, edgecolor=colour, lw=0.55, alpha=0.070, zorder=0))
    nx.draw_networkx_edges(graph, positions, ax=ax, edge_color="#AAB1BA", width=0.38, alpha=0.48, connectionstyle="arc3,rad=0.05")
    degrees = dict(graph.degree())
    for evidence, marker in [("PWAS", "o"), ("EWAS", "D"), ("Both", "h")]:
        genes = [gene for gene in graph if support.get(gene, "PWAS") == evidence]
        colours = [base.MICRO_COLOUR if module_class[node_to_module[gene]] == "micro" else base.MODULE_STYLE[(system, "Unique", node_to_module[gene])][1] for gene in genes]
        ax.scatter([positions[g][0] for g in genes], [positions[g][1] for g in genes], s=[15 + 6.7 * np.sqrt(max(1, degrees[g])) for g in genes], c=colours, marker=marker, edgecolors="#39424E", linewidths=0.31, zorder=3)
    occupied: list[tuple[float, float, float, float]] = []
    for module in sorted(centres, key=lambda m: (-module_sizes[m], m)):
        if module_class[module] == "micro":
            continue
        label, colour = base.MODULE_STYLE[(system, "Unique", module)]
        x, y, width, height = split.choose_label_position(centres[module], radii[module], label, positions, occupied)
        occupied.append((x - width / 2, x + width / 2, y - height / 2, y + height / 2))
        ax.text(x, y, label, ha="center", va="center", fontsize=6.0, color="#20252B", linespacing=0.92, zorder=6,
                bbox={"boxstyle": "round,pad=0.15", "facecolor": "white", "edgecolor": colour, "linewidth": 0.55, "alpha": 0.93})
        colour_items.append((label.replace("\n", " "), colour))
    ax.set(xlim=(-1.20, 1.20), ylim=(-1.14, 1.18), aspect="equal")
    ax.axis("off")
    add_system_icon(ax, system)
    ax.text(0.072, 1.055, SYSTEM_TITLE[system], transform=ax.transAxes, fontsize=8.6, fontweight="bold", ha="left", va="center", color="#22272E")
    return colour_items


def colour_handles(items: list[tuple[str, str]]) -> list[Line2D]:
    return [Line2D([0], [0], marker="o", color="none", markerfacecolor=colour, markeredgecolor="#39424E", markeredgewidth=0.35, markersize=5.1, label=label) for label, colour in items]


def main() -> None:
    edges = pd.read_csv(base.RESULTS / "11_network_edges_by_system.csv")
    nodes = pd.read_csv(base.RESULTS / "10_network_nodes_by_system.csv")
    summaries = pd.read_csv(base.RESULTS / "25_STRING_panel_module_summary_curated.csv")
    membership = pd.read_csv(base.RESULTS / "22_STRING_panel_module_genes.csv")
    modules = summaries.merge(membership[["system", "variant", "module_id", "gene_symbol"]], on=["system", "variant", "module_id"], how="left")
    plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig = plt.figure(figsize=(7.20, 4.10), constrained_layout=False)
    grid = fig.add_gridspec(2, 2, height_ratios=[0.79, 0.21], wspace=0.045, hspace=0.03)
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])]
    legend_ax = fig.add_subplot(grid[1, :])
    fig.subplots_adjust(left=0.035, right=0.992, top=0.940, bottom=0.035)
    respiratory_items = draw_panel(axes[0], "Respiratory", edges, nodes, modules, 0)
    cardio_items = draw_panel(axes[1], "Cardiovascular/cerebrovascular", edges, nodes, modules, 1)
    legend_ax.axis("off")
    shape_handles = [
        Line2D([0], [0], marker="o", color="none", label="PWAS protein", markerfacecolor="white", markeredgecolor="#39424E", markersize=5.4),
        Line2D([0], [0], marker="D", color="none", label="EWAS CpG", markerfacecolor="white", markeredgecolor="#39424E", markersize=5.0),
        Line2D([0], [0], marker="h", color="none", label="Both", markerfacecolor="white", markeredgecolor="#39424E", markersize=5.8),
        Line2D([0], [0], marker="o", color="none", label="Micro-module", markerfacecolor=base.MICRO_COLOUR, markeredgecolor="#39424E", markersize=5.4),
    ]
    legend_ax.text(0.000, 0.92, "Figure legend", fontsize=6.5, fontweight="bold", ha="left", va="top", color="#22272E")
    legend_ax.text(0.125, 0.92, "Node shape: omics evidence", fontsize=5.8, ha="left", va="top", color="#22272E")
    shape_legend = legend_ax.legend(handles=shape_handles, loc="upper left", bbox_to_anchor=(0.125, 0.78), ncol=4, frameon=False, fontsize=5.25, handletextpad=0.28, columnspacing=0.92, borderaxespad=0.0)
    legend_ax.add_artist(shape_legend)
    legend_ax.text(0.000, 0.43, "Node colour / halo: curated functional module", fontsize=5.8, ha="left", va="top", color="#22272E")
    legend_ax.text(0.350, 0.43, "Respiratory", fontsize=5.5, fontweight="bold", ha="left", va="top", color=THEME_COLOUR["Respiratory"])
    legend_ax.text(0.675, 0.43, "Cardiovascular/cerebrovascular", fontsize=5.5, fontweight="bold", ha="left", va="top", color=THEME_COLOUR["Cardiovascular/cerebrovascular"])
    left = legend_ax.legend(handles=colour_handles(respiratory_items), loc="upper left", bbox_to_anchor=(0.350, 0.33), ncol=1, frameon=False, fontsize=4.95, handletextpad=0.28, labelspacing=0.20, borderaxespad=0.0)
    legend_ax.add_artist(left)
    legend_ax.legend(handles=colour_handles(cardio_items), loc="upper left", bbox_to_anchor=(0.675, 0.33), ncol=1, frameon=False, fontsize=4.95, handletextpad=0.28, labelspacing=0.20, borderaxespad=0.0)
    base_path = base.FIGURES / "Figure7E_System_STRING_functional_modules_unique_layout_legend"
    for suffix, kwargs in [(".pdf", {}), (".svg", {}), (".png", {"dpi": 600}), (".tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
        fig.savefig(base_path.with_suffix(suffix), bbox_inches="tight", pad_inches=0.012, **kwargs)
    plt.close(fig)
    print(f"Wrote {base_path.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
