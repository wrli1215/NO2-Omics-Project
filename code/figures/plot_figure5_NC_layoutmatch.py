#!/usr/bin/env python3
# Render the Figure 5 layout from approved selected-term plotting tables.

from __future__ import annotations

import csv
import math
import os
import platform
import sys
import textwrap
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
FIGURE5_DATA_DIR = os.environ.get("NO2_OMICS_FIGURE5_DATA_DIR")
if not FIGURE5_DATA_DIR:
    raise RuntimeError("Set NO2_OMICS_FIGURE5_DATA_DIR to the approved Figure 5 input directory.")
DATA = Path(FIGURE5_DATA_DIR)
FIGURES = ROOT / "results" / "Figure05"
LOGS = ROOT / "results" / "logs"

AB_SOURCE = DATA / "Figure5AB_selected_terms_source.csv"
C_SOURCE = DATA / "Figure5C_selected_terms_source.csv"
WIN_ORDER = ["short", "mid", "long"]
WIN_LABELS = {"short": "Short-term", "mid": "Mid-term", "long": "Long-term"}
WIN_COLORS = {"short": "#B55D60", "mid": "#5875A4", "long": "#59A14F"}
PANEL_HIGH = {"EWAS": WIN_COLORS["short"], "PWAS": WIN_COLORS["mid"]}
CLASS_COLORS = {"Common": "#6B6B6B", "EWAS-only": "#B55D60", "PWAS-only": "#5875A4"}
DB_LABELS = {"GO_BP": "GO-BP", "GO_MF": "GO-MF", "GO_CC": "GO-CC", "KEGG": "KEGG", "Reactome": "Reactome"}
PURPLE = LinearSegmentedColormap.from_list("figure5_purple", ["#F8F6FA", "#7F658D", "#7F658D"])


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def title_case(value: object) -> str:
    text = str(value).replace("_", " ").strip()
    return text.title()


def compact_term(value: object) -> str:
    """Apply the original figure's established display-only label vocabulary.

    The full source term remains in the exported tables.  These replacements only
    prevent the fixed-height original panels from becoming unreadable.
    """
    raw = str(value)
    lower = raw.lower()
    label = title_case(raw)
    if "dengue virus genome translation and replication" in lower:
        return "DENV Replication"
    if "dengue virus infection" in lower:
        return "Host Antiviral Response"
    if "hcmv infection" in lower:
        return "Host Viral Response"
    if "regulation of pd l1 cd274 expression" in lower:
        return "PD-L1/CD274 Regulation"
    if "positive regulation of hematopoietic progenitor cell differentiation" in lower:
        return "Hematopoietic Progenitor Differentiation"
    if "positive regulation of chromosome organization" in lower:
        return "Chromosome Organization"
    if "nls bearing protein import into nucleus" in lower:
        return "NLS-dependent Nuclear Import"
    if "leukocyte transendothelial migration" in lower:
        return "Leukocyte Migration"
    if "generation of precursor metabolites and energy" in lower:
        return "Energy Precursor Metabolism"
    if "sulfur compound metabolic process" in lower:
        return "Sulfur Metabolism"
    if "runx1 regulates genes involved in megakaryocyte differentiation and platelet function" in lower:
        return "RUNX1/Megakaryocyte-Platelet Differentiation"
    if "diseases of signal transduction by growth factor receptors and second messengers" in lower:
        return "Growth-factor Receptor/Second-messenger Signaling"
    return label


def wrap_label(text: str, width: int) -> str:
    return "\n".join(textwrap.wrap(text, width=width, break_long_words=False, break_on_hyphens=False))


def safe_neglog10(values: pd.Series) -> pd.Series:
    values = pd.to_numeric(values, errors="coerce")
    values = values.where(values > 0)
    return -np.log10(values)


def load_selected_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    require(AB_SOURCE.exists(), f"Missing immutable A/B selected-term table: {AB_SOURCE}")
    require(C_SOURCE.exists(), f"Missing immutable C selected-term table: {C_SOURCE}")
    ab = pd.read_csv(AB_SOURCE)
    c = pd.read_csv(C_SOURCE)

    required_ab = {"database", "term_id", "term_name", "omics", "window", "original_rank", "P", "FDR", "fold_enrichment"}
    required_c = {"term_key", "database", "term_name", "category_rank", "final_category", "EWAS_minimum_P", "PWAS_minimum_P", "EWAS_FDR_at_minimum_P", "PWAS_FDR_at_minimum_P"}
    require(required_ab.issubset(ab.columns), "A/B table lacks required plotting fields")
    require(required_c.issubset(c.columns), "C table lacks required plotting fields")
    expected_ab = {(omics, window): 10 for omics in ("EWAS", "PWAS") for window in WIN_ORDER}
    observed_ab = ab.groupby(["omics", "window"]).size().to_dict()
    require(observed_ab == expected_ab, f"Unexpected selected A/B grouping: {observed_ab}")
    expected_c = {"Common": 13, "EWAS-only": 3, "PWAS-only": 4}
    observed_c = c.groupby("final_category").size().to_dict()
    require(observed_c == expected_c, f"Unexpected selected C grouping: {observed_c}")

    for frame in (ab, c):
        for column in frame.columns:
            if column.endswith("_P") or column in {"P", "FDR", "fold_enrichment"} or column.endswith("_FDR"):
                frame[column] = pd.to_numeric(frame[column], errors="coerce")

    ab["minus_log10_raw_P"] = safe_neglog10(ab["P"])
    ab["display_term"] = ab["term_name"].map(compact_term)
    ab["display_term_wrapped"] = ab["display_term"].map(lambda x: wrap_label(x, 31))
    c["display_term"] = c["term_name"].map(compact_term)
    c["display_term_wrapped"] = c.apply(
        lambda row: wrap_label(f"{DB_LABELS.get(row['database'], row['database'])}: {row['display_term']}", 29), axis=1
    )
    c["EWAS_minus_log10_raw_P"] = safe_neglog10(c["EWAS_minimum_P"])
    c["PWAS_minus_log10_raw_P"] = safe_neglog10(c["PWAS_minimum_P"])
    c["EWAS_FDR_significant"] = c["EWAS_FDR_at_minimum_P"].lt(0.05) & c["EWAS_FDR_at_minimum_P"].notna()
    c["PWAS_FDR_significant"] = c["PWAS_FDR_at_minimum_P"].lt(0.05) & c["PWAS_FDR_at_minimum_P"].notna()

    return ab, c


def add_gradient_key(ax: plt.Axes, *, label: str, low: float, high: float, cmap: mpl.colors.Colormap,
                     xy: tuple[float, float], width: float, height: float, n: int = 7, label_size: float = 5.1) -> None:
    x0, y0 = xy
    for idx in range(n):
        x = x0 + width * idx / n
        ax.add_patch(Rectangle((x, y0), width / n, height, transform=ax.transAxes,
                               facecolor=cmap(idx / max(n - 1, 1)), edgecolor="none", clip_on=False, zorder=8))
    ax.add_patch(Rectangle((x0, y0), width, height, transform=ax.transAxes,
                           facecolor="none", edgecolor="#666666", linewidth=0.22, clip_on=False, zorder=9))
    ax.text(x0 - 0.045, y0 + height / 2, label, transform=ax.transAxes, ha="right", va="center",
            fontsize=label_size, color="#222222", clip_on=False)
    ax.text(x0, y0 - 0.022, f"{low:g}", transform=ax.transAxes, ha="left", va="top",
            fontsize=label_size - 0.2, color="#222222", clip_on=False)
    ax.text(x0 + width, y0 - 0.022, f"{high:g}", transform=ax.transAxes, ha="right", va="top",
            fontsize=label_size - 0.2, color="#222222", clip_on=False)


def add_class_key(ax: plt.Axes) -> None:
    x = 0.705
    y = 1.115
    ax.text(x - 0.024, y + 0.014, "Term class", transform=ax.transAxes, ha="right", va="center",
            fontsize=4.9, color="#222222", clip_on=False)
    for idx, label in enumerate(("Common", "EWAS-only", "PWAS-only")):
        xx = x + idx * 0.107
        ax.add_patch(Rectangle((xx, y), 0.014, 0.027, transform=ax.transAxes, facecolor=CLASS_COLORS[label],
                               edgecolor="none", clip_on=False, zorder=8))
        ax.text(xx + 0.018, y + 0.0135, label, transform=ax.transAxes, ha="left", va="center",
                fontsize=4.6, color="#222222", clip_on=False)


def style_bar_axis(ax: plt.Axes, show_xlabel: bool) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#333333")
    ax.spines["bottom"].set_color("#333333")
    ax.spines["left"].set_linewidth(0.45)
    ax.spines["bottom"].set_linewidth(0.45)
    ax.grid(axis="x", color="#EEEEEE", linewidth=0.42, zorder=0)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="x", labelsize=6.0, length=2.0, width=0.42, pad=1.5, colors="#222222")
    ax.tick_params(axis="y", labelsize=5.35, length=0, pad=1.0, colors="#222222")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    if show_xlabel:
        ax.set_xlabel(r"$-\log_{10}(P)$", fontsize=6.9, labelpad=1.5, color="#222222")
    else:
        ax.set_xlabel("")
        ax.tick_params(axis="x", labelbottom=False)


def draw_bar_panel(axes: list[plt.Axes], table: pd.DataFrame, omics: str) -> None:
    panel = table.loc[table["omics"].eq(omics)].copy()
    require(len(panel) == 30, f"Expected 30 fixed selected {omics} rows")
    fc_min, fc_max = float(panel["fold_enrichment"].min()), float(panel["fold_enrichment"].max())
    norm = Normalize(vmin=fc_min, vmax=fc_max if fc_max > fc_min else fc_min + 1)
    cmap = LinearSegmentedColormap.from_list(f"{omics}_fc", ["#F2F2F2", PANEL_HIGH[omics]])

    for idx, window in enumerate(WIN_ORDER):
        ax = axes[idx]
        dat = panel.loc[panel["window"].eq(window)].sort_values("original_rank", kind="stable").copy()
        require(len(dat) == 10, f"Expected 10 fixed {omics} {window} rows")
        ypos = np.arange(len(dat))
        colors = cmap(norm(dat["fold_enrichment"].to_numpy(dtype=float)))
        ax.barh(ypos, dat["minus_log10_raw_P"], height=0.72, color=colors,
                edgecolor="#333333", linewidth=0.30, zorder=3)
        ax.set_yticks(ypos, dat["display_term_wrapped"].tolist())
        ax.invert_yaxis()
        ax.set_title(WIN_LABELS[window], loc="left", fontsize=7.0, fontweight="bold", pad=2.6, color="#222222")
        style_bar_axis(ax, show_xlabel=(idx == len(WIN_ORDER) - 1))
        max_x = max(0.2, float(dat["minus_log10_raw_P"].max()) * 1.11)
        ax.set_xlim(0, max_x)
    add_gradient_key(axes[0], label="FC", low=fc_min, high=fc_max, cmap=cmap,
                     xy=(0.67, 1.105), width=0.29, height=0.034, n=7, label_size=5.2)


def draw_bubble_panel(ax: plt.Axes, table: pd.DataFrame) -> None:
    category_order = ["Common", "EWAS-only", "PWAS-only"]
    panel = pd.concat(
        [table.loc[table["final_category"].eq(category)].sort_values("category_rank", kind="stable") for category in category_order],
        ignore_index=True,
    )
    require(len(panel) == 20, "Expected 20 fixed selected C terms")
    xpos = np.arange(len(panel), dtype=float)
    panel["x_position"] = xpos
    norm = Normalize(vmin=0.0, vmax=12.0, clip=True)  # Original panel capped colour mapping at 12.

    for omics, y_value, rawp_col, fdr_col in (
        ("EWAS", 1.00, "EWAS_minus_log10_raw_P", "EWAS_FDR_significant"),
        ("PWAS", 1.35, "PWAS_minus_log10_raw_P", "PWAS_FDR_significant"),
    ):
        visible = panel[rawp_col].notna()
        dat = panel.loc[visible]
        fills = PURPLE(norm(dat[rawp_col].clip(upper=12.0)))
        edges = np.where(dat[fdr_col].to_numpy(dtype=bool), "#222222", "#A6A6A6")
        widths = np.where(dat[fdr_col].to_numpy(dtype=bool), 0.55, 0.30)
        for xx, fill, edge, linewidth in zip(dat["x_position"], fills, edges, widths):
            ax.scatter(xx, y_value, s=49, marker="o", facecolors=[fill], edgecolors=[edge], linewidths=linewidth, zorder=5)
    for xx, category in zip(panel["x_position"], panel["final_category"]):
        ax.scatter(xx, 0.68, s=22, marker="s", color=CLASS_COLORS[category], edgecolors="none", zorder=5)

    ax.set_xlim(-0.82, len(panel) - 0.18)
    ax.set_ylim(0.58, 1.63)
    ax.set_yticks([1.00, 1.35], ["EWAS", "PWAS"])
    ax.set_xticks(xpos, panel["display_term_wrapped"].tolist())
    ax.set_title("EWAS vs PWAS enriched pathways", loc="left", fontsize=8.0, fontweight="bold", pad=5.5, color="#222222")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#333333")
    ax.spines["bottom"].set_color("#333333")
    ax.spines["left"].set_linewidth(0.45)
    ax.spines["bottom"].set_linewidth(0.45)
    ax.tick_params(axis="y", labelsize=7.0, length=0, pad=1.5, colors="#222222")
    ax.tick_params(axis="x", labelsize=5.05, length=0, pad=2.6, colors="#222222")
    for label in ax.get_xticklabels():
        label.set_rotation(60)
        label.set_ha("right")
        label.set_va("top")
        label.set_rotation_mode("anchor")
        label.set_linespacing(0.82)
    add_gradient_key(ax, label=r"$-\log_{10}(P)$", low=0, high=12, cmap=PURPLE,
                     xy=(0.365, 1.105), width=0.17, height=0.030, n=7, label_size=4.9)
    add_class_key(ax)
    ax.text(0.01, -0.06, "Square: Common / EWAS-only / PWAS-only; black outline: FDR < 0.05",
            transform=ax.transAxes, ha="left", va="top", fontsize=4.55, color="#3A3A3A", clip_on=False)


def check_text_bounds(fig: plt.Figure) -> list[str]:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    warnings: list[str] = []
    for text in fig.findobj(match=mpl.text.Text):
        if not text.get_visible() or not text.get_text().strip():
            continue
        bbox = text.get_window_extent(renderer=renderer)
        if bbox.x0 < -1 or bbox.x1 > width + 1 or bbox.y0 < -1 or bbox.y1 > height + 1:
            warnings.append(f"Potential canvas clipping: {text.get_text().replace(chr(10), ' / ')}")
    return warnings


def save_figure(fig: plt.Figure) -> dict[str, Path]:
    FIGURES.mkdir(parents=True, exist_ok=True)
    outputs = {
        "pdf": FIGURES / "Figure5_NC_layoutmatch.pdf",
        "svg": FIGURES / "Figure5_NC_layoutmatch.svg",
        "png": FIGURES / "Figure5_NC_layoutmatch.png",
        "tiff": FIGURES / "Figure5_NC_layoutmatch.tiff",
    }
    fig.savefig(outputs["pdf"], format="pdf", facecolor="white")
    fig.savefig(outputs["svg"], format="svg", facecolor="white")
    fig.savefig(outputs["png"], format="png", dpi=600, facecolor="white")
    fig.savefig(outputs["tiff"], format="tiff", dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    return outputs


def quality_control(outputs: dict[str, Path], ab: pd.DataFrame, c: pd.DataFrame, clipping: list[str]) -> list[str]:
    messages = [
        "Input-selection status: read-only frozen selected-term tables; no term-selection function was executed.",
        f"A/B fixed selected rows: {len(ab)} (EWAS short/mid/long = 10 each; PWAS short/mid/long = 10 each).",
        f"C fixed selected rows: {len(c)} (Common = 13; EWAS-only = 3; PWAS-only = 4).",
    ]
    png_expected = (int(round(8.27 * 600)), int(round(10.0 * 600)))
    for kind in ("png", "tiff"):
        with Image.open(outputs[kind]) as image:
            dpi = image.info.get("dpi", (None, None))
            messages.append(f"{kind.upper()}: {image.size[0]} x {image.size[1]} px; DPI metadata={dpi}.")
            require(image.size == png_expected, f"Unexpected {kind} raster dimensions: {image.size}")
            require(all(value is not None and value >= 599 for value in dpi), f"{kind} DPI metadata is below 600: {dpi}")
    try:
        from pypdf import PdfReader
        pdf = PdfReader(str(outputs["pdf"]))
        image_count = sum(len(page.images) for page in pdf.pages)
        require(len(pdf.pages) == 1, "PDF must contain exactly one page")
        require(image_count == 0, f"PDF includes {image_count} embedded raster image object(s)")
        messages.append("PDF: one page; zero embedded raster image objects (vector content confirmed structurally).")
    except ImportError:
        messages.append("PDF vector structural check skipped because pypdf is unavailable.")
    svg_root = ET.parse(outputs["svg"]).getroot()
    svg_images = [node for node in svg_root.iter() if node.tag.endswith("image")]
    require(len(svg_images) == 0, f"SVG includes {len(svg_images)} raster image element(s)")
    messages.append("SVG: no raster image element (vector content confirmed structurally).")
    if clipping:
        messages.extend(clipping)
    else:
        messages.append("Fixed-canvas text-bound check: no labels extend beyond the Figure 5 canvas.")
    return messages


def export_data(ab: pd.DataFrame, c: pd.DataFrame) -> None:
    a = ab.loc[ab["omics"].eq("EWAS")].sort_values(["window", "original_rank"], key=lambda s: s.map({"short": 0, "mid": 1, "long": 2}) if s.name == "window" else s)
    b = ab.loc[ab["omics"].eq("PWAS")].sort_values(["window", "original_rank"], key=lambda s: s.map({"short": 0, "mid": 1, "long": 2}) if s.name == "window" else s)
    c_order = pd.Categorical(c["final_category"], categories=["Common", "EWAS-only", "PWAS-only"], ordered=True)
    c_used = c.assign(_category_order=c_order).sort_values(["_category_order", "category_rank"]).drop(columns="_category_order")
    a.to_csv(DATA / "figure5A_plot_data.csv", index=False)
    b.to_csv(DATA / "figure5B_plot_data.csv", index=False)
    c_used.to_csv(DATA / "figure5C_plot_data.csv", index=False)
    pd.concat([a.assign(panel="A"), b.assign(panel="B"), c_used.assign(panel="C")], ignore_index=True, sort=False).to_csv(
        DATA / "figure5_selected_terms_used.csv", index=False
    )


def write_logs(messages: list[str], outputs: dict[str, Path]) -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    session = [
        f"UTC timestamp: {now}",
        f"Python: {sys.version}",
        f"Platform: {platform.platform()}",
        f"matplotlib: {mpl.__version__}",
        f"pandas: {pd.__version__}",
        f"numpy: {np.__version__}",
        f"Pillow: {Image.__version__}",
        "Font family requested: Arial",
        "Original layout reference: v2/Figure5/code/01_plot_Figure5_main_and_supplement.R",
        "Frozen content sources: data/Figure5AB_selected_terms_source.csv; data/Figure5C_selected_terms_source.csv",
        "No enrichment, ranking, Jaccard filtering, or term selection is implemented or executed by this script.",
    ]
    (LOGS / "session_info.txt").write_text("\n".join(session) + "\n", encoding="utf-8")
    (LOGS / "plot_figure5_NC_layoutmatch.log").write_text("\n".join(messages) + "\n", encoding="utf-8")
    with (LOGS / "output_manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["file", "bytes"])
        for path in outputs.values():
            writer.writerow([path.name, path.stat().st_size])


def main() -> None:
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 6.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })
    ab, c = load_selected_data()
    export_data(ab, c)
    fig = plt.figure(figsize=(8.27, 10.0), facecolor="white")
    outer = fig.add_gridspec(
        2, 1, height_ratios=[1.00, 0.62], hspace=0.16,
        left=0.115, right=0.988, top=0.938, bottom=0.145,
    )
    top = outer[0].subgridspec(3, 2, hspace=0.26, wspace=0.76)
    axes_a = [fig.add_subplot(top[row, 0]) for row in range(3)]
    axes_b = [fig.add_subplot(top[row, 1]) for row in range(3)]
    ax_c = fig.add_subplot(outer[1, 0])

    draw_bar_panel(axes_a, ab, "EWAS")
    draw_bar_panel(axes_b, ab, "PWAS")
    draw_bubble_panel(ax_c, c)
    bbox_a0, bbox_b0, bbox_c = axes_a[0].get_position(), axes_b[0].get_position(), ax_c.get_position()
    fig.text((bbox_a0.x0 + bbox_a0.x1) / 2, 0.955, "EWAS functional enrichment", ha="center", va="bottom",
             fontsize=7.5, fontweight="bold", color="#222222")
    fig.text((bbox_b0.x0 + bbox_b0.x1) / 2, 0.955, "PWAS functional enrichment", ha="center", va="bottom",
             fontsize=7.5, fontweight="bold", color="#222222")
    fig.text(0.005, 0.987, "A", ha="left", va="top", fontsize=11, fontweight="bold", color="#111111")
    fig.text(0.503, 0.987, "B", ha="left", va="top", fontsize=11, fontweight="bold", color="#111111")
    fig.text(0.005, bbox_c.y1 + 0.014, "C", ha="left", va="top", fontsize=11, fontweight="bold", color="#111111")

    clipping = check_text_bounds(fig)
    outputs = save_figure(fig)
    messages = quality_control(outputs, ab, c, clipping)
    write_logs(messages, outputs)
    for line in messages:
        print(line)
    print(f"Wrote: {ROOT}")
    plt.close(fig)


if __name__ == "__main__":
    main()
