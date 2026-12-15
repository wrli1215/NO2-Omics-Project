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
