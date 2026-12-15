#!/usr/bin/env python3
# Apply final Figure 5C symbol-size and spacing settings.

from pathlib import Path

LAUNCHER = Path(__file__).resolve()
BASE_RENDERER = LAUNCHER.with_name("render_figure5_NC_ABclear_Coriginal.py")
code = BASE_RENDERER.read_text(encoding="utf-8")

code = code.replace(
    "top=0.958, bottom=0.445, hspace=0.20, wspace=0.76)",
    "top=0.958, bottom=0.465, hspace=0.20, wspace=0.76)", 1)
code = code.replace(
    "ax_c = fig.add_axes([0.070, 0.095, 0.905, 0.255])",
    "ax_c = fig.add_axes([0.070, 0.205, 0.905, 0.185])", 1)

anchor = 'namespace = {"__name__": "__main__", "__file__": str(SOURCE)}\n'
addition = '''replace_once('return "Growth-factor Receptor/Second-messenger Signaling"', 'return "Growth-factor Signaling"')
replace_once('ax.scatter(xx, 0.68, s=22', 'ax.scatter(xx, 0.602, s=22')
replace_once('s=49, marker="o"', 's=196.0, marker="o"')
replace_once('s=22, marker="s"', 's=70.4, marker="s"')
replace_once('("EWAS", 1.00, "EWAS_minus_log10_raw_P"', '("EWAS", 0.735, "EWAS_minus_log10_raw_P"')
replace_once('("PWAS", 1.35, "PWAS_minus_log10_raw_P"', '("PWAS", 0.883, "PWAS_minus_log10_raw_P"')
replace_once('ax.set_ylim(0.58, 1.63)', 'ax.set_ylim(0.55, 1.25)')
replace_once('ax.set_yticks([1.00, 1.35]', 'ax.set_yticks([0.735, 0.883]')
'''
if anchor not in code:
    raise RuntimeError("Expected renderer insertion point was not found.")
code = code.replace(anchor, addition + anchor, 1)

namespace = {"__name__": "__main__", "__file__": str(BASE_RENDERER)}
exec(compile(code, str(BASE_RENDERER), "exec"), namespace)

(LAUNCHER.parents[2] / "results" / "logs" / "C_symbols80_equalgap_update.txt").write_text(
    "Figure 5C physical geometry update\n"
    "C axes: 4.699 cm tall; data limits 0.55-1.25.\n"
    "Circles: 196.0 pt^2 (14.0 pt diameter), 80% of previous size.\n"
    "Squares: 70.4 pt^2 (8.390 pt side), 80% of previous size.\n"
    "Square centre y=0.602; lower edge is 0.2 cm above x-axis.\n"
    "EWAS y=0.735; PWAS y=0.883; both inter-symbol edge gaps are 0.5 cm.\n"
    "No terms, values, colours, FDR states, ranking, enrichment, or selection changed.\n",
    encoding="utf-8",
)
