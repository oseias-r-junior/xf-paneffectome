"""
Figure 1, Panel A — effector-candidate filtering funnel.

Reads the per-stage protein lists from XNP_pipeline.xlsx and renders the funnel. No new
computation; this is a re-visualisation of numbers already produced by the pipeline.

TWO THINGS THIS SCRIPT GETS RIGHT THAT A NAIVE VERSION DOES NOT
---------------------------------------------------------------
1. It counts UNIQUE `gene_name`, not spreadsheet rows. The sheets contain a few duplicated rows,
   so `len(df)` yields 4290 / 423 / 29 / 25 where the true counts are 4288 / 421 / 27 / 23.
   The manuscript reports 421 candidates and 49 with targeting signals (27 NLS, 23 TP, 1 both) —
   those are the unique-gene numbers, and only they reconcile.

2. The funnel BRANCHES; it is not one monotonic chain. Verified by subset analysis of the sheets:

       all (4288)
         └─ secreted_proteins (1034)
              └─ no_TMD (912)
                   └─ Subcellular_Localization (539)
                        └─ SB_size_exclusion (474)
                             └─ SB_hypothetical (421)   ← the candidate pool
                                  ├─ NLS (27)
                                  └─ mTP_cTP (23)       (1 protein in both -> 49 unique)

   Plotting NLS and mTP_cTP as further steps of a single descending bar chart would be wrong:
   they are sibling subsets of the same parent, not sequential filters.

LEGACY SHEETS
-------------
`size_exclusion` (33) and `hypothetical` (27) are an older parallel path that branches off
SB_size_exclusion and converges on exactly the same 27 proteins as the NLS sheet (verified: the
`hypothetical` and `NLS` sets are identical). They also have 25 columns instead of 31, i.e. a
different vintage. They are excluded from the figure as redundant. Set INCLUDE_LEGACY = True to
inspect them.

Run on: laptop.
"""
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

XLSX = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
OUT_DIR = Path("figures")
ID_COL = "gene_name"
INCLUDE_LEGACY = False

MAIN_CHAIN = [
    ("all", "All pangenome proteins"),
    ("secreted_proteins", "Predicted secreted\n(SignalP / SecretomeP)"),
    ("no_TMD", "No transmembrane domain\n(DeepTMHMM)"),
    ("Subcellular_Localization", "Host-organelle localization\n(WoLF PSORT)"),
    ("SB_size_exclusion", "Size exclusion"),
    ("SB_hypothetical", "Hypothetical / uncharacterised"),
]
BRANCHES = [
    ("NLS", "Nuclear localization\nsignal (NLS)", "#457b9d"),
    ("mTP_cTP", "Organelle transit\npeptide (mTP / cTP)", "#2a9d8f"),
]
LEGACY = ["size_exclusion", "hypothetical"]

# The manuscript's reported numbers. The script fails loudly if the spreadsheet stops agreeing.
EXPECTED = {"SB_hypothetical": 421, "NLS": 27, "mTP_cTP": 23, "union": 49, "overlap": 1}


def unique_ids(df: pd.DataFrame) -> set:
    if ID_COL not in df.columns:
        sys.exit(f"'{ID_COL}' column missing — sheet layout changed, check the spreadsheet.")
    return set(df[ID_COL].dropna().astype(str))


def main():
    if not XLSX.exists():
        sys.exit(f"Not found: {XLSX}\nRun this from the repository root.")
    xl = pd.ExcelFile(XLSX)
    sets = {s: unique_ids(xl.parse(s)) for s in xl.sheet_names}

    print("Stage counts (unique genes / spreadsheet rows):")
    for s in xl.sheet_names:
        rows = len(xl.parse(s))
        flag = "  [legacy, excluded]" if s in LEGACY else ""
        dup = "" if rows == len(sets[s]) else f"  <- {rows - len(sets[s])} duplicate row(s)"
        print(f"  {s:26s} {len(sets[s]):6d} / {rows:<6d}{dup}{flag}")

    nls, tp = sets["NLS"], sets["mTP_cTP"]
    overlap, union = len(nls & tp), len(nls | tp)
    print(f"\nNLS n={len(nls)} · TP n={len(tp)} · both={overlap} · union={union}")

    problems = []
    for k, want in EXPECTED.items():
        got = {"union": union, "overlap": overlap}.get(k, len(sets.get(k, ())))
        if got != want:
            problems.append(f"{k}: expected {want}, got {got}")
    if problems:
        print("\nWARNING — spreadsheet no longer matches the manuscript's reported numbers:")
        for p in problems:
            print(f"    {p}")
        print("  Reconcile before using this figure.")
    else:
        print("All counts match the manuscript (421 candidates; 49 targeted = 27 NLS + 23 TP - 1).")

    # ---------------- figure ----------------
    # Labels sit OUTSIDE the funnel with leader lines: the lower bands are only a few percent of
    # the top width, so nothing legible fits inside them. Widths stay strictly linear in n — no
    # log or sqrt rescaling, which would flatter the figure at the cost of misrepresenting it.
    chain = [(lbl, len(sets[s])) for s, lbl in MAIN_CHAIN if s in sets]
    top = chain[0][1]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(11, 8))

    FUNNEL_X, LABEL_X = 0.0, 0.62      # funnel centred at 0; labels start here
    band_h, gap = 1.0, 0.22

    for i, (label, n) in enumerate(chain):
        y = -i * (band_h + gap)
        half = n / top / 2
        half_next = chain[i + 1][1] / top / 2 if i + 1 < len(chain) else half
        ax.add_patch(Polygon(
            [(-half, y), (half, y), (half_next, y - band_h), (-half_next, y - band_h)],
            closed=True, facecolor="#2b6cb0", edgecolor="white", alpha=0.9, linewidth=1.5))
        ymid = y - band_h / 2
        ax.annotate(f"{label}   (n = {n:,})", xy=(max(half, half_next), ymid),
                    xytext=(LABEL_X, ymid), ha="left", va="center", fontsize=9.5,
                    arrowprops=dict(arrowstyle="-", color="#bbb", lw=0.9,
                                    shrinkA=0, shrinkB=4))

    # Sibling branches: subsets of the SAME parent, drawn side by side, not stacked.
    y0 = -len(chain) * (band_h + gap) - 0.45
    for j, (sheet, label, color) in enumerate(BRANCHES):
        if sheet not in sets:
            continue
        n, cx, w = len(sets[sheet]), -0.26 + j * 0.52, 0.2
        ax.add_patch(Polygon([(cx - w, y0), (cx + w, y0), (cx + w, y0 - band_h), (cx - w, y0 - band_h)],
                             closed=True, facecolor=color, edgecolor="white", linewidth=1.5))
        ax.text(cx, y0 - band_h / 2, f"{label}\nn = {n}", ha="center", va="center",
                color="white", fontsize=9, fontweight="bold")
        ax.plot([0, cx], [y0 + 0.45, y0], color="#999", lw=1, zorder=0)

    ax.text(0, y0 - band_h - 0.4,
            f"{union} unique candidates carry a predicted host-targeting signal "
            f"({overlap} carries both)", ha="center", va="top", fontsize=9.5, style="italic")

    ax.set_xlim(-0.6, 1.55)
    ax.set_ylim(y0 - band_h - 0.9, 0.35)
    ax.axis("off")
    ax.set_title("Figure 1A — Effector candidate filtering funnel",
                 fontsize=13, pad=16, loc="left", x=0.02)
    plt.tight_layout()
    for ext in ("svg", "png"):
        plt.savefig(OUT_DIR / f"fig1_panel_A_funnel.{ext}", dpi=300 if ext == "png" else None,
                    bbox_inches="tight")
    print(f"\nSaved {OUT_DIR}/fig1_panel_A_funnel.{{svg,png}}")

    if INCLUDE_LEGACY:
        print("\nLegacy sheets:")
        for s in LEGACY:
            print(f"  {s}: n={len(sets[s])}; identical to NLS? {sets[s] == nls}")


if __name__ == "__main__":
    main()
