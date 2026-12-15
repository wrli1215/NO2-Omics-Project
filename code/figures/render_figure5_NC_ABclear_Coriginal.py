#!/usr/bin/env python3
# Apply final Figure 5 label and compact-layout settings.

from pathlib import Path


LAUNCHER = Path(__file__).resolve()
SOURCE = LAUNCHER.with_name("plot_figure5_NC_layoutmatch.py")
code = SOURCE.read_text(encoding="utf-8")


def replace_once(old: str, new: str, count: int = 1) -> None:
    global code
    if code.count(old) < count:
        raise RuntimeError(f"Expected source fragment not found enough times: {old}")
    code = code.replace(old, new, count)
replace_once("figsize=(8.27, 10.0)", "figsize=(8.27, 10.0)")
label_anchor = "    return label\n\n\ndef wrap_label"
label_rules = '''    if "toxin transmembrane transporter activity" in lower:
        return "Toxin Transporter Activity"
    if "regulation of actin cytoskeleton" in lower:
        return "Actin Cytoskeleton Regulation"
    if "3 utr mediated mrna destabilization" in lower:
        return "3'UTR-mediated mRNA Decay"
    if "protein localization to nucleus" in lower:
        return "Nuclear Protein Localization"
    if "protein tyrosine phosphatase activity" in lower:
        return "Protein Tyrosine Phosphatase"
    if "positive regulation of exocytosis" in lower:
        return "Exocytosis Regulation"
    if "positive regulation of dna metabolic process" in lower:
        return "DNA Metabolism Regulation"
    if "rna polymerase ii transcription repressor complex" in lower:
        return "RNA Pol II Repressor Complex"
    if "cell fate commitment involved in formation of primary germ layer" in lower:
        return "Primary Germ-layer Cell Fate"
    if "ficolin 1 rich granule lumen" in lower:
        return "Ficolin-1 Granule Lumen"
    if "influenza viral rna transcription and replication" in lower:
        return "Influenza RNA Replication"
    return label


def wrap_label'''
replace_once(label_anchor, label_rules)
replace_once("label_size - 0.2", "label_size", count=2)
replace_once("labelsize=5.35", "labelsize=6.0")
replace_once("label_size=5.2)", "label_size=6.0)")
replace_once("fontsize=8.0, fontweight=\"bold\"", "fontsize=7.0, fontweight=\"bold\"")
replace_once("labelsize=5.05", "labelsize=6.0")
replace_once("label_size=4.9)", "label_size=6.0)")
replace_once("fontsize=4.9, color=\"#222222\"", "fontsize=6.0, color=\"#222222\"")
replace_once("fontsize=4.6, color=\"#222222\"", "fontsize=6.0, color=\"#222222\"")
replace_once("fontsize=7.5, fontweight=\"bold\"", "fontsize=7.0, fontweight=\"bold\"", count=2)
replace_once('ax.set_xlabel(r"$-\\log_{10}(P)$"', 'ax.set_xlabel("-log10(P)"')
replace_once('label=r"$-\\log_{10}(P)$"', 'label="-log10(P)"')
old_layout = '''    fig = plt.figure(figsize=(8.27, 10.0), facecolor="white")
    outer = fig.add_gridspec(
        2, 1, height_ratios=[1.00, 0.62], hspace=0.16,
        left=0.115, right=0.988, top=0.938, bottom=0.145,
    )
    top = outer[0].subgridspec(3, 2, hspace=0.26, wspace=0.76)
    axes_a = [fig.add_subplot(top[row, 0]) for row in range(3)]
    axes_b = [fig.add_subplot(top[row, 1]) for row in range(3)]
    ax_c = fig.add_subplot(outer[1, 0])
'''
new_layout = '''    fig = plt.figure(figsize=(8.27, 10.0), facecolor="white")
    top = fig.add_gridspec(3, 2, left=0.178, right=0.978, top=0.958, bottom=0.445, hspace=0.20, wspace=0.76)
    axes_a = [fig.add_subplot(top[row, 0]) for row in range(3)]
    axes_b = [fig.add_subplot(top[row, 1]) for row in range(3)]
    ax_c = fig.add_axes([0.070, 0.095, 0.905, 0.255])
'''
replace_once(old_layout, new_layout)
replace_once("0.955, \"EWAS functional enrichment\"", "0.972, \"EWAS functional enrichment\"")
replace_once("0.955, \"PWAS functional enrichment\"", "0.972, \"PWAS functional enrichment\"")
replace_once("s=49, marker=\"o\"", "s=49, marker=\"o\"")

namespace = {"__name__": "__main__", "__file__": str(SOURCE)}
exec(compile(code, str(SOURCE), "exec"), namespace)

(LAUNCHER.parents[2] / "results" / "logs" / "ABclear_Coriginal_update.txt").write_text(
    "A/B clarity and original-C restoration\n"
    "A/B: vertical facets expanded; display-only compact labels applied; 6 pt term labels retained.\n"
    "C: independent full-width axes (left=0.070, width=0.905), matching source pC_main intent.\n"
    "C source coordinates retained: category strip .68; EWAS 1.00; PWAS 1.35; limits .58-1.63; bubble size 7 pt.\n"
    "No selected term, plotted source value, ranking, enrichment, or filtering was changed.\n",
    encoding="utf-8",
)
