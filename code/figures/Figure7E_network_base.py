#!/usr/bin/env python3
# Render functional-module STRING networks for Figure 7E.

from __future__ import annotations

import math
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
import networkx as nx
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
FIGURE7_DATA_DIR = os.environ.get("NO2_OMICS_FIGURE7_DATA_DIR")
if not FIGURE7_DATA_DIR:
    raise RuntimeError("Set NO2_OMICS_FIGURE7_DATA_DIR to the approved Figure 7E network-input directory.")
RESULTS = Path(FIGURE7_DATA_DIR)
FIGURES = ROOT / "results" / "Figure07"
DATA = ROOT / "results" / "Figure07"
LOGS = ROOT / "results" / "logs"

PANELS = [
    ("Respiratory", "Full", "Respiratory system", "Full gene set"),
    ("Respiratory", "Unique", "Respiratory system", "System-unique genes"),
    ("Cardiovascular/cerebrovascular", "Full", "Cardiovascular/cerebrovascular system", "Full gene set"),
    ("Cardiovascular/cerebrovascular", "Unique", "Cardiovascular/cerebrovascular system", "System-unique genes"),
]
MODULE_STYLE = {
    ("Respiratory", "Full", "M01"): ("Signalling &\nmatrix", "#4E79A7"),
    ("Respiratory", "Full", "M02"): ("Protein & energy\nmetabolism", "#E39D3E"),
    ("Respiratory", "Full", "M03"): ("Immune &\ninflammation", "#D65F5F"),
    ("Respiratory", "Full", "M04"): ("Chromatin\nremodelling", "#8B6BB2"),
    ("Respiratory", "Full", "M05"): ("RNA\nsplicing", "#5B9AA0"),
    ("Respiratory", "Full", "M06"): ("Mitochondrial\nrespiration", "#4C956C"),
    ("Respiratory", "Full", "M07"): ("Redox\ndetoxification", "#78A33C"),
    ("Respiratory", "Full", "M08"): ("Cytoskeletal\norganisation", "#C76B98"),
    ("Respiratory", "Full", "M09"): ("COPII\ntrafficking", "#3F7C8A"),
    ("Respiratory", "Unique", "M01"): ("EGFR/NF-kB\nsignalling", "#4E79A7"),
    ("Respiratory", "Unique", "M02"): ("Immune &\ninflammation", "#D65F5F"),
    ("Respiratory", "Unique", "M03"): ("Translation &\nenergy", "#E39D3E"),
    ("Respiratory", "Unique", "M04"): ("Antibacterial\ndefence", "#CB6A39"),
    ("Respiratory", "Unique", "M05"): ("Redox\ndetoxification", "#78A33C"),
    ("Respiratory", "Unique", "M06"): ("Chromatin /\nnucleosome", "#8B6BB2"),
    ("Respiratory", "Unique", "M07"): ("COPII\ntrafficking", "#3F7C8A"),
    ("Cardiovascular/cerebrovascular", "Full", "M01"): ("Vascular &\nadhesion", "#4E79A7"),
    ("Cardiovascular/cerebrovascular", "Full", "M02"): ("Energy\nmetabolism", "#E39D3E"),
    ("Cardiovascular/cerebrovascular", "Full", "M03"): ("Chromatin /\nnucleosome", "#8B6BB2"),
    ("Cardiovascular/cerebrovascular", "Full", "M04"): ("Translation", "#E39D3E"),
    ("Cardiovascular/cerebrovascular", "Full", "M05"): ("Lipid\nmetabolism", "#CC7B3B"),
    ("Cardiovascular/cerebrovascular", "Full", "M06"): ("Cardiac\nelectrophysiology", "#D65F5F"),
    ("Cardiovascular/cerebrovascular", "Full", "M07"): ("RNA 3′\nprocessing", "#5B9AA0"),
    ("Cardiovascular/cerebrovascular", "Unique", "M01"): ("Energy & nucleotide\nmetabolism", "#E39D3E"),
    ("Cardiovascular/cerebrovascular", "Unique", "M02"): ("Adhesion &\ncoagulation", "#4E79A7"),
    ("Cardiovascular/cerebrovascular", "Unique", "M03"): ("Cardiac\ndevelopment", "#D65F5F"),
    ("Cardiovascular/cerebrovascular", "Unique", "M04"): ("Cardiac\nelectrophysiology", "#D65F5F"),
    ("Cardiovascular/cerebrovascular", "Unique", "M05"): ("Cell junctions &\nconduction", "#C76B98"),
    ("Cardiovascular/cerebrovascular", "Unique", "M06"): ("Chromatin /\nnucleosome", "#8B6BB2"),
}
MICRO_COLOUR = "#B8BEC7"


def compact_graph(system: str, variant: str, edges: pd.DataFrame) -> nx.Graph:
    d = edges.loc[
        (edges.entity_kind.eq("system"))
        & (edges.entity_id.eq(system))
        & (edges.network_type.eq("STRING"))
        & (edges.variant.eq(variant))
        & (edges.is_genuine_gene_edge.astype(str).str.lower().eq("true"))
    ].copy()
    graph = nx.Graph()
    for row in d.itertuples(index=False):
        graph.add_edge(str(row.source_gene), str(row.target_gene), weight=float(row.combined_score) / 1000.0)
    keep = set().union(*(set(c) for c in nx.connected_components(graph) if len(c) > 2))
    return graph.subgraph(keep).copy()


def module_centres(graph: nx.Graph, node_to_module: dict[str, str], module_sizes: dict[str, int], seed: int) -> dict[str, np.ndarray]:
    modules = sorted(module_sizes, key=lambda m: (-module_sizes[m], m))
    mg = nx.Graph()
    mg.add_nodes_from(modules)
    for u, v, attr in graph.edges(data=True):
        a, b = node_to_module[u], node_to_module[v]
        if a == b:
            continue
        strength = float(attr.get("weight", 0.7))
        if mg.has_edge(a, b):
            mg[a][b]["weight"] += strength
        else:
            mg.add_edge(a, b, weight=strength)
    if len(mg) == 1:
        return {modules[0]: np.zeros(2)}
    centres = nx.spring_layout(mg, seed=seed, weight="weight", k=1.65, iterations=300, scale=0.83)
    centres = {m: np.asarray(centres[m], dtype=float) for m in modules}
    radii = {m: 0.075 + 0.021 * math.sqrt(module_sizes[m]) for m in modules}
    for _ in range(240):
        moved = {m: np.zeros(2) for m in modules}
        for i, a in enumerate(modules):
            for b in modules[i + 1 :]:
                delta = centres[b] - centres[a]
                distance = float(np.linalg.norm(delta))
                direction = delta / distance if distance > 1e-8 else np.array([1.0, 0.0])
                target = radii[a] + radii[b] + 0.115
                if distance < target:
                    shift = (target - distance) * 0.017 * direction
                    moved[a] -= shift
                    moved[b] += shift
        for m in modules:
            centres[m] += moved[m]
    extent = max(max(abs(c[0]), abs(c[1])) for c in centres.values())
    if extent > 0.92:
        centres = {m: c * (0.92 / extent) for m, c in centres.items()}
    return centres


def grouped_layout(graph: nx.Graph, node_to_module: dict[str, str], module_sizes: dict[str, int], seed: int) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, float]]:
    centres = module_centres(graph, node_to_module, module_sizes, seed)
    positions: dict[str, np.ndarray] = {}
    radii: dict[str, float] = {}
    for order, module in enumerate(sorted(module_sizes, key=lambda m: (-module_sizes[m], m))):
        members = sorted(n for n in graph if node_to_module[n] == module)
        subgraph = graph.subgraph(members)
        local = nx.spring_layout(subgraph, seed=seed + order + 1, weight="weight", k=0.8, iterations=180, scale=1.0)
        raw = np.array([local[n] for n in members])
        max_extent = max(float(np.abs(raw).max()), 1e-8)
        radius = 0.070 + 0.025 * math.sqrt(len(members))
        radii[module] = radius
        for node in members:
            positions[node] = centres[module] + np.asarray(local[node]) * (radius / max_extent)
    return positions, centres, radii


def draw_panel(ax: plt.Axes, system: str, variant: str, system_label: str, variant_label: str, edges: pd.DataFrame, node_info: pd.DataFrame, modules: pd.DataFrame, panel_index: int) -> list[dict[str, object]]:
    graph = compact_graph(system, variant, edges)
    membership = modules.loc[(modules.system.eq(system)) & (modules.variant.eq(variant))].copy()
    curated = membership.loc[:, ["module_id", "module_class", "n_genes", "functional_annotation"]].drop_duplicates("module_id")
    node_to_module = dict(zip(membership.gene_symbol, membership.module_id))
    missing = set(graph).difference(node_to_module)
    if missing:
        raise RuntimeError(f"{system}/{variant}: module assignments missing for {sorted(missing)}")
    module_sizes = {row.module_id: int(row.n_genes) for row in curated.itertuples(index=False)}
    module_class = dict(zip(curated.module_id, curated.module_class))
    positions, centres, radii = grouped_layout(graph, node_to_module, module_sizes, seed=120 + panel_index * 17)
    support = (
        node_info.loc[(node_info.entity_kind.eq("system")) & (node_info.entity_id.eq(system)) & (node_info.network_type.eq("STRING")) & (node_info.variant.eq(variant))]
        .groupby("gene_symbol")["omics_support"].agg(lambda x: "Both" if "Both" in set(x) or ({"PWAS", "EWAS"} <= set(x)) else sorted(set(x))[0]).to_dict()
    )
    for module, centre in centres.items():
        if module_class[module] == "micro":
            continue
        radius = radii[module]
        _, colour = MODULE_STYLE.get((system, variant, module), ("Functional\nmodule", "#7A8793"))
        ax.add_patch(Ellipse(tuple(centre), 2.35 * radius, 1.95 * radius, facecolor=colour, edgecolor=colour, lw=0.65, alpha=0.085, zorder=0))
    nx.draw_networkx_edges(graph, positions, ax=ax, edge_color="#AAB1BA", width=0.38, alpha=0.48, connectionstyle="arc3,rad=0.05")
    degrees = dict(graph.degree())
    for omics, marker in [("PWAS", "o"), ("EWAS", "D"), ("Both", "h")]:
        nodes = [n for n in graph if support.get(n, "PWAS") == omics]
        colours = [MICRO_COLOUR if module_class[node_to_module[n]] == "micro" else MODULE_STYLE.get((system, variant, node_to_module[n]), ("", "#7A8793"))[1] for n in nodes]
        sizes = [16 + 8.0 * math.sqrt(max(1, degrees[n])) for n in nodes]
        ax.scatter([positions[n][0] for n in nodes], [positions[n][1] for n in nodes], s=sizes, c=colours, marker=marker, edgecolors="#39424E", linewidths=0.34, zorder=3)

    label_rows: list[dict[str, object]] = []
    for module, centre in centres.items():
        if module_class[module] == "micro":
            continue
        label, colour = MODULE_STYLE.get((system, variant, module), ("Functional\nmodule", "#7A8793"))
        ax.text(centre[0], centre[1] + radii[module] + 0.036, label, ha="center", va="bottom", fontsize=5.7, color="#20252B", linespacing=0.92, zorder=6, bbox={"boxstyle": "round,pad=0.16", "facecolor": "white", "edgecolor": colour, "linewidth": 0.55, "alpha": 0.90})
        label_rows.append({"system": system, "variant": variant, "module_id": module, "display_label": label.replace("\n", " "), "colour": colour, "curated_annotation": curated.set_index("module_id").loc[module, "functional_annotation"]})
    ax.set_xlim(-1.18, 1.18)
    ax.set_ylim(-1.18, 1.23)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.00, 1.065, system_label, transform=ax.transAxes, fontsize=8.2, fontweight="bold", ha="left", va="bottom")
    ax.text(0.00, 1.008, variant_label, transform=ax.transAxes, fontsize=6.6, color="#59616D", ha="left", va="bottom")
    ax.text(0.995, 1.008, f"{graph.number_of_nodes()} genes | {graph.number_of_edges()} STRING links", transform=ax.transAxes, fontsize=5.8, color="#59616D", ha="right", va="bottom")
    return label_rows


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    edges = pd.read_csv(RESULTS / "11_network_edges_by_system.csv")
    node_info = pd.read_csv(RESULTS / "10_network_nodes_by_system.csv")
    modules = pd.read_csv(RESULTS / "25_STRING_panel_module_summary_curated.csv")
    memberships = pd.read_csv(RESULTS / "22_STRING_panel_module_genes.csv")
    modules = modules.merge(memberships[["system", "variant", "module_id", "gene_symbol"]], on=["system", "variant", "module_id"], how="left")

    plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(7.20, 8.05), constrained_layout=False)
    fig.subplots_adjust(left=0.045, right=0.985, top=0.895, bottom=0.105, wspace=0.075, hspace=0.185)
    fig.text(0.045, 0.964, "E", fontsize=14, fontweight="bold", ha="left", va="top")
    fig.text(0.083, 0.963, "Functional modules in system-level STRING networks", fontsize=10.2, fontweight="bold", ha="left", va="top")
    fig.text(0.083, 0.937, "Node colour: curated functional module; node shape: omics evidence.  STRING v12.0, confidence score ≥0.700; isolated genes and two-gene components omitted.", fontsize=6.1, color="#4E5661", ha="left", va="top")

    labels: list[dict[str, object]] = []
    for index, (system, variant, system_label, variant_label) in enumerate(PANELS):
        labels.extend(draw_panel(axes.flat[index], system, variant, system_label, variant_label, edges, node_info, modules, index))

    handles = [
        Line2D([0], [0], marker="o", color="none", label="PWAS protein", markerfacecolor="#FFFFFF", markeredgecolor="#39424E", markersize=5.6),
        Line2D([0], [0], marker="D", color="none", label="EWAS CpG", markerfacecolor="#FFFFFF", markeredgecolor="#39424E", markersize=5.2),
        Line2D([0], [0], marker="h", color="none", label="Both", markerfacecolor="#FFFFFF", markeredgecolor="#39424E", markersize=6.0),
        Line2D([0], [0], marker="o", color="none", label="Unlabelled grey: 3-gene micro-module", markerfacecolor=MICRO_COLOUR, markeredgecolor="#39424E", markersize=5.6),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.045), ncol=4, frameon=False, fontsize=6.0, columnspacing=1.55, handletextpad=0.35)
    fig.text(0.045, 0.075, "Functional labels are curated from the existing STRING-module enrichment results; matching colours within a panel denote the labelled module.", fontsize=5.7, color="#4E5661", ha="left")

    base = FIGURES / "Figure7E_System_STRING_functional_modules"
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.02)
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight", pad_inches=0.02)
    fig.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight", pad_inches=0.02)
    fig.savefig(base.with_suffix(".tiff"), dpi=600, bbox_inches="tight", pad_inches=0.02, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    labels_df = pd.DataFrame(labels).sort_values(["system", "variant", "module_id"])
    labels_df.to_csv(DATA / "Figure7E_functional_module_labels_used.csv", index=False)
    (LOGS / "plot_figure7E_functional_modules.log").write_text(
        "Rendered function-annotated network panels from existing filtered STRING edges and curated module annotations.\n"
        "No STRING query and no enrichment calculation was run.\n"
        "Node fill = curated functional module; shape = PWAS/EWAS/both evidence.\n",
        encoding="utf-8",
    )
    print(f"Wrote {base.with_suffix('.pdf')}")
    print(f"Wrote {DATA / 'Figure7E_functional_module_labels_used.csv'}")


if __name__ == "__main__":
    main()
