#!/usr/bin/env python3
"""Draw the Figure 7 disease-gene demo network from supplied node/edge tables.

Inputs: network_nodes_demo.csv and network_edges_demo.csv. Output: Figure7_demo.pdf.
This is an offline renderer of supplied STRING-derived edges; it makes no database call.
"""

from pathlib import Path
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd


def plot_figure7(nodes_csv: Path, edges_csv: Path, output: Path) -> None:
    nodes = pd.read_csv(nodes_csv)
    edges = pd.read_csv(edges_csv)
    graph = nx.from_pandas_edgelist(edges, source="source", target="target")
    attrs = nodes.set_index("id").to_dict("index")
    nx.set_node_attributes(graph, attrs)
    pos = nx.spring_layout(graph, seed=20261210, k=0.8)
    plt.figure(figsize=(6.2, 4.8))
    nx.draw_networkx_edges(graph, pos, alpha=0.35, edge_color="#7E6A8A", width=1.2)
    diseases = [n for n, d in graph.nodes(data=True) if d.get("type") == "disease"]
    genes = [n for n in graph if n not in diseases]
    nx.draw_networkx_nodes(graph, pos, nodelist=genes, node_shape="s", node_color="#D9D9D9", edgecolors="#555555", node_size=480)
    nx.draw_networkx_nodes(graph, pos, nodelist=diseases, node_shape="o", node_color="#9B7EAC", edgecolors="#4A3B53", node_size=720)
    nx.draw_networkx_labels(graph, pos, font_size=8)
    plt.title("Disease-gene network", fontsize=11, fontweight="bold")
    plt.axis("off"); plt.tight_layout(); plt.savefig(output); plt.close()


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 4:
        raise SystemExit("Usage: plot_figure7.py <nodes.csv> <edges.csv> <output.pdf>")
    plot_figure7(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))