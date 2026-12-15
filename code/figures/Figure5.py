#!/usr/bin/env python3
# Render the final compact Figure 5 layout.

from pathlib import Path

LAUNCHER = Path(__file__).resolve()
BASE_RENDERER = LAUNCHER.with_name("render_figure5_NC_Csymbols80_equalgap_final.py")
code = BASE_RENDERER.read_text(encoding="utf-8")
old_axes = 'ax_c = fig.add_axes([0.070, 0.205, 0.905, 0.185])'
new_axes = 'ax_c = fig.add_axes([0.070, 0.2726, 0.905, 0.1174])'
if old_axes not in code:
    raise RuntimeError("Expected C axes allocation was not found.")
code = code.replace(old_axes, new_axes, 1)
old_ylim = "replace_once('ax.set_ylim(0.58, 1.63)', 'ax.set_ylim(0.55, 1.25)')"
new_ylim = "replace_once('ax.set_ylim(0.58, 1.63)', 'ax.set_ylim(0.55, 0.994)')"
if old_ylim not in code:
    raise RuntimeError("Expected C y-limit update was not found.")
code = code.replace(old_ylim, new_ylim, 1)

namespace = {"__name__": "__main__", "__file__": str(BASE_RENDERER)}
exec(compile(code, str(BASE_RENDERER), "exec"), namespace)

(LAUNCHER.parents[2] / "results" / "logs" / "C_symbols80_equalgap_ytight_update.txt").write_text(
    "Figure 5C y-axis tightening update\n"
    "C y-axis: 0.55 to 0.994; C axes height: 2.981 cm.\n"
    "PWAS centre remains y=0.883 with a 14 pt (0.4939 cm) circle.\n"
    "The y-axis maximum lies 0.5 cm above the PWAS circle upper edge.\n"
    "The 0.2 cm square-to-x-axis and both 0.5 cm symbol-edge gaps are unchanged.\n"
    "No term, plotted value, colour mapping, FDR state, rank, enrichment, or selection changed.\n",
    encoding="utf-8",
)
