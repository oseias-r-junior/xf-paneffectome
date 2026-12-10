#!/usr/bin/env python3
"""Figure 1A -- candidate filtering funnel, publication layout: larger fonts, no title, no explanatory note.

Same numbers as 08_filtering_funnel_plot.py (unique gene_name per sheet of XNP_pipeline.xlsx; 4,288 / 1,034 / 912 / 539 / 474 / 421,
NLS 27, mTP/cTP 23). The explanatory sentence goes to the legend. Labels sit outside the funnel with leader lines at 13 pt, the two
branch boxes at 12 pt bold, so the figure stays readable when the composite is reduced to column width.

Run from the project root:  python3 xf-effectome-pangenome/scripts/fig1_pangenome/20_funnel_large_font.py
Out: figures/fig1A_funnel_large.{svg,png}
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Polygon

XLSX = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
OUT = Path("figures")
MAIN = [("all", "All pangenome proteins"), ("secreted_proteins", "Predicted secreted\n(SignalP / SecretomeP)"),
        ("no_TMD", "No transmembrane domain\n(DeepTMHMM)"), ("Subcellular_Localization", "Host-organelle localization\n(WoLF PSORT)"),
        ("SB_size_exclusion", "Size exclusion"), ("SB_hypothetical", "Hypothetical / uncharacterised")]
BRANCH = [("NLS", "Nuclear localization\nsignal (NLS)", "#457b9d"), ("mTP_cTP", "Organelle transit\npeptide (mTP / cTP)", "#2a9d8f")]
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})

xl = pd.ExcelFile(XLSX)
sets = {s: set(xl.parse(s)["gene_name"].dropna().astype(str)) for s in xl.sheet_names}
want = {"SB_hypothetical": 421, "NLS": 27, "mTP_cTP": 23}
bad = {k: len(sets[k]) for k, v in want.items() if len(sets[k]) != v}
if bad:
    sys.exit(f"counts changed: {bad}")
chain = [(lbl, len(sets[s])) for s, lbl in MAIN]
top = chain[0][1]
fig, ax = plt.subplots(figsize=(8.2, 7.4))
band, gap, LX = 1.0, 0.24, 0.62
for i, (lbl, n) in enumerate(chain):
    y = -i * (band + gap)
    half, nxt = n / top / 2, (chain[i + 1][1] / top / 2 if i + 1 < len(chain) else n / top / 2)
    ax.add_patch(Polygon([(-half, y), (half, y), (nxt, y - band), (-nxt, y - band)], closed=True, facecolor="#2b6cb0", edgecolor="white", alpha=0.92, linewidth=1.5))
    ym = y - band / 2
    ax.annotate(f"{lbl}   (n = {n:,})", xy=(max(half, nxt), ym), xytext=(LX, ym), ha="left", va="center", fontsize=13,
                arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=1.0, shrinkA=0, shrinkB=4))
y0 = -len(chain) * (band + gap) - 0.5
for j, (sheet, lbl, col) in enumerate(BRANCH):
    n, cx, w = len(sets[sheet]), -0.42 + j * 0.84, 0.40
    ax.add_patch(Polygon([(cx - w, y0), (cx + w, y0), (cx + w, y0 - 1.25), (cx - w, y0 - 1.25)], closed=True, facecolor=col, edgecolor="white"))
    ax.text(cx, y0 - 0.625, f"{lbl}\nn = {n}", ha="center", va="center", color="white", fontsize=12, fontweight="bold")
    ax.plot([0, cx], [y0 + 0.5, y0], color="#999999", lw=1.2, zorder=0)
ax.set_xlim(-0.85, 2.0)
ax.set_ylim(y0 - 1.4, 0.3)
ax.axis("off")
fig.tight_layout()
OUT.mkdir(exist_ok=True)
for ext in ("svg", "png"):
    fig.savefig(OUT / f"fig1A_funnel_large.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
print("-> figures/fig1A_funnel_large.{svg,png}")
