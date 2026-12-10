#!/usr/bin/env python3
"""Figure 3 panels, publication style: no titles, no explanatory sentences (those go in the legend).

  A  Tajima's D of every candidate against the core-genome distribution of its own subspecies (violins)
  B  omega (dN/dS) of every candidate against the whole pan-genome, as ONE cumulative curve. This replaces the
     old pair of bar charts (a bar for omega = 0 + a histogram for omega > 0): the step at omega = 0 is the
     omega = 0 class, the curve after it is the omega > 0 distribution, and the candidates sit on it.
  C  conservation percentile: diversity (segregating sites per analysable column) of every candidate against the
     core genes of its own subspecies, one small panel per subspecies

Five subspecies (fastidiosa, multiplex, pauca, morus, sandyi). Candidates = vermilion filled circles, the same
colour as the named Xyps in Figure 2; reference genes = open grey circles. Candidates that sit on exactly the same
spot share one label ("Xyp1, Xyp4"): ties are shown as ties, not spread apart.

Inputs (written by scripts 04-06 and 08, run on the cluster):
    qc/table_selection_pressure/{tajimas_d_by_clade,tajimas_d_null_distribution,tajimas_d_null_conservation,
                                 conservation_percentile,dnds_extracted}.tsv
Run from the repo root:   python scripts/table_selection_pressure/09_fig3_panels.py [--qc DIR] [--out figures/fig3]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tajima_core import XYPS  # noqa: E402

CLADES = ["fastidiosa", "multiplex", "pauca", "morus", "sandyi"]
CAND = "#C0392B"            # candidates (same vermilion as the named Xyps in Figure 2)
REF = "#8A8A8A"             # reference genes (open circles)
BG = "#D5D5D5"              # background distributions
PARALOGUE = "#8a6d3b"
PARALOGUE_SHIFT_FRAC = 0.5
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "font.size": 12,
                     "axes.linewidth": 1.0})


def save(fig, out, name, dpi=300):
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(out / f"{name}.{ext}", dpi=dpi, bbox_inches="tight")
    print("->", out / f"{name}.svg / .png")
    plt.close(fig)


def groups(xs, ys, labels):
    """Merge candidates that sit on exactly the same spot -> [(x, y, 'Xyp1, Xyp4')]."""
    d = {}
    for x, y, lab in zip(xs, ys, labels):
        d.setdefault((round(float(x), 9), round(float(y), 3)), []).append(lab)
    return [(x, y, ", ".join(sorted(v))) for (x, y), v in d.items()]


REFERENCE_LABELS = ["recA", "recG", "rpoB", "rpoD", "gyrA", "atpD1", "dnaQ", "gapA",
                    "groL", "groS", "lesA", "pglA", "pilY1_1"]      # same reference set as script 07


def stack_offsets(ys, gap=11.0, step=15.0):
    """Vertical label offsets (points) for labels sorted by y: a label whose point is within `gap` y-units of the
    previous one is lifted by `step` points above it, so close neighbours never print on top of each other."""
    offs, prev_y, prev_o = [], None, 0.0
    for y in ys:
        o = prev_o + step if prev_y is not None and y - prev_y < gap else 0.0
        offs.append(o)
        prev_y, prev_o = y, o
    return offs


CONTROLS = ["lesA", "rpoB"]    # panels A and C: lesA = high-diversity reference, rpoB = conserved reference
CTRL_TXT = "#555555"
# manual label offsets (points) for the few crowded spots in panel A: (subspecies, label) -> (dx, dy); control labels get a leader line
NUDGE_A = {("pauca", "Xyp4"): (-16, 15), ("pauca", "Xyp5"): (-6, -19), ("sandyi", "rpoB"): (-52, 30)}
D_TOL = 0.15         # candidates closer than this in Tajima's D (same subspecies) share one label


def spread_labels(ys, sep=7.0, lo=2.0, hi=104.0):
    """Label y positions (data units) for points sorted by y: keep the order, enforce `sep` between neighbours and stay
    inside [lo, hi], moving every label as little as possible (iterative symmetric push)."""
    p = [float(y) for y in ys]
    for _ in range(200):
        moved = False
        for i in range(len(p) - 1):
            gap = p[i + 1] - p[i]
            if gap < sep - 1e-9:
                push = (sep - gap) / 2
                p[i] -= push; p[i + 1] += push; moved = True
        p = [min(max(v, lo), hi) for v in p]
        if not moved:
            break
    return p


def paralogue_driven(clade, null):
    if "D_shift_from_paralogues" not in clade:
        return {}
    spread = null.groupby("clade")["tajimas_D"].std().mean()
    sub = clade.dropna(subset=["D_shift_from_paralogues"])
    sub = sub[sub["D_shift_from_paralogues"].abs() >= PARALOGUE_SHIFT_FRAC * spread]
    return {(r["gene"], r["clade"]): (r["tajimas_D"], r["tajimas_D_one_copy"]) for _, r in sub.iterrows()}


def clean(ax, left=True):
    for s in ("top", "right") + (() if left else ("left",)):
        ax.spines[s].set_visible(False)


# ---------------------------------------------------------------- A
def panel_tajima(clade, null, out):
    cl = [c for c in CLADES if (null.clade == c).any()]
    flagged = paralogue_driven(clade, null)
    fig, ax = plt.subplots(figsize=(7.6, 1.15 * len(cl) + 0.9))
    rng = np.random.default_rng(11)
    for i, c in enumerate(cl):
        y = len(cl) - 1 - i
        vals = null[null.clade == c]["tajimas_D"].dropna().to_numpy()
        if vals.size > 3:
            v = ax.violinplot([vals], positions=[y], vert=False, widths=0.85, showextrema=False)
            for b in v["bodies"]:
                b.set_facecolor(BG); b.set_alpha(0.75); b.set_edgecolor("none")
            ax.plot([np.median(vals)] * 2, [y - 0.34, y + 0.34], color="#555555", lw=2, zorder=4)
        sub = clade[(clade.clade == c) & clade["informative"].astype(bool)
                    & clade["gene"].isin(list(XYPS) + CONTROLS)].dropna(subset=["tajimas_D"])
        k = 0
        cand_pts = []
        for _, r in sub.sort_values("tajimas_D").iterrows():
            cand = r["gene"] in XYPS
            yy = y + rng.uniform(-0.17, 0.17)
            if (r["gene"], c) in flagged:
                d_full, d_one = flagged[(r["gene"], c)]
                ax.annotate("", xy=(d_one, yy), xytext=(d_full, yy),
                            arrowprops=dict(arrowstyle="->", color=PARALOGUE, lw=1.2, shrinkA=2, shrinkB=2), zorder=5)
                ax.scatter([d_full], [yy], marker="x", s=60, c=PARALOGUE, linewidths=2, zorder=6)
                ax.scatter([d_one], [yy], marker="o", s=26, facecolors="none", edgecolors=PARALOGUE, linewidths=1.3, zorder=6)
            else:
                ax.scatter([r["tajimas_D"]], [yy], s=80 if cand else 38, c=CAND if cand else "none",
                           edgecolors=CAND if cand else REF, linewidths=1.3, zorder=6)
            if cand:
                cand_pts.append((r["tajimas_D"], yy, XYPS[r["gene"]]))
            else:
                xl = flagged[(r["gene"], c)][0] if (r["gene"], c) in flagged else r["tajimas_D"]
                nud = NUDGE_A.get((c, r["gene"]))
                ax.annotate(r["gene"], (xl, yy), xytext=nud or (0, 10), textcoords="offset points", ha="center",
                            fontsize=11, style="italic", color=CTRL_TXT, zorder=7,
                            arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=0.8, shrinkA=1, shrinkB=4) if nud else None)
        # one label per cluster of candidates whose D lies within D_TOL (e.g. the four Xyps at D ~ 2.2 in sandyi)
        cluster = []
        for pt in sorted(cand_pts) + [None]:
            if pt is not None and cluster and pt[0] - cluster[-1][0] <= D_TOL:
                cluster.append(pt)
                continue
            if cluster:
                names = sorted(p[2] for p in cluster)
                nums = [int(n[3:]) for n in names]
                lab = (f"Xyp{nums[0]}–{nums[-1]}" if len(nums) > 2 and nums == list(range(nums[0], nums[-1] + 1))
                       else ", ".join(names))
                ax.annotate(lab, (np.mean([p[0] for p in cluster]), max(p[1] for p in cluster)),
                            xytext=NUDGE_A.get((c, lab), (0, 12 if k % 2 == 0 else -18)), textcoords="offset points",
                            ha="center", fontsize=12,
                            fontweight="bold", color=CAND, zorder=7,
                            bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.8))
                k += 1
            cluster = [pt] if pt is not None else []
    ax.axvline(0, color="#bbbbbb", lw=1, ls=":", zorder=1)
    ax.set_yticks(range(len(cl)))
    ax.set_yticklabels(cl[::-1], style="italic", fontsize=13)
    ax.set_xlabel("Tajima's D", fontsize=14)
    clean(ax, left=False)
    ax.tick_params(axis="y", length=0)
    save(fig, out, "fig3A_tajimaD")


# ---------------------------------------------------------------- B
def panel_omega(dnds, out):
    d = dnds[dnds.get("omega_reliable", pd.Series(True, index=dnds.index)).astype(bool)].dropna(subset=["omega"])
    allv = np.sort(d["omega"].clip(lower=0).to_numpy())
    n = allv.size
    n0 = int((allv <= 0).sum())
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    xs = np.concatenate([[0], allv])
    ax.step(xs, np.concatenate([[0], np.arange(1, n + 1) / n * 100]), where="post", color="#8C8C8C", lw=2.2, zorder=2)
    ax.set_xscale("symlog", linthresh=1e-3, linscale=0.45)
    ax.axvline(1.0, color="#999999", lw=1.1, ls="--", zorder=1)

    def pct(w):                      # midpoint percentile, ties shared
        return ((allv <= w).mean() + (allv < w).mean()) / 2 * 100

    # reference genes with omega > 0 are drawn and named (recA, groL); the ones with omega = 0 sit under the tied Xyp point
    # and are not drawn. lesA and rpoB (the controls of panels A and C) have no reliable omega.
    refs = d[d["label"].isin(REFERENCE_LABELS) & (d["omega"] > 0)]
    ax.scatter(refs["omega"], [pct(w) for w in refs["omega"]], s=48, facecolors="none", edgecolors=REF, linewidths=1.5, zorder=4)
    for _, r_ in refs.iterrows():
        ax.annotate(r_["label"], (r_["omega"], pct(r_["omega"])), xytext=(-8, 9), textcoords="offset points", ha="right",
                    va="bottom", fontsize=11, style="italic", color="#555555", zorder=7)
    c = d[d["label"].isin(XYPS.values())]
    for k, (x, y, lab) in enumerate(sorted(groups(c["omega"].clip(lower=0), [pct(max(w, 0)) for w in c["omega"]], c["label"]),
                                           key=lambda t: t[1])):
        ax.scatter([x], [y], s=95, c=CAND, edgecolors="white", linewidths=0.8, zorder=6)
        ax.annotate(lab, (x, y), xytext=(12, 8 if x == 0 else 0), textcoords="offset points", ha="left", va="center",
                    fontsize=12, fontweight="bold", color=CAND, zorder=7)
    ax.set_xlim(-2e-4, 12)
    ax.set_ylim(0, 101)
    ax.set_xticks([0, 1e-3, 1e-2, 1e-1, 1, 10])
    ax.set_xticklabels(["0", r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", r"$10^{0}$", r"$10^{1}$"], fontsize=12)
    ax.tick_params(axis="y", labelsize=12)
    ax.set_xlabel("dN/dS (ω)", fontsize=14)
    ax.set_ylabel("percentile of pan-genome clusters\nat or below this ω", fontsize=14)
    clean(ax)
    save(fig, out, "fig3B_omega")
    print(f"   omega panel: {n} clusters, {n0} with omega = 0 ({n0 / n:.1%})")


# ---------------------------------------------------------------- C
def panel_conservation(pct_tab, cons, out):
    cl = [c for c in CLADES if (pct_tab.clade == c).any()]
    cons = cons.copy()
    cons["density"] = np.where(cons["columns_analysable"] > 0, cons["segregating_sites"] / cons["columns_analysable"], np.nan)
    fig, axes = plt.subplots(1, len(cl), figsize=(3.3 * len(cl), 3.7), sharey=True)
    for ax, c in zip(np.atleast_1d(axes), cl):
        b = np.sort(cons[(cons.clade == c)]["density"].dropna().to_numpy())
        ax.plot(np.concatenate([[0], b]), np.concatenate([[0], np.arange(1, b.size + 1) / b.size * 100]), color="#8C8C8C", lw=2.0, drawstyle="steps-post")
        ax.set_xscale("symlog", linthresh=1e-4)
        ax.axhline(25, color="#cccccc", lw=1, ls=":")
        s = pct_tab[pct_tab.clade == c]
        r_ = s[s["label"].isin(CONTROLS)]
        ax.scatter(r_["density"], r_["percentile_conservation"], s=48, facecolors="none", edgecolors=REF, linewidths=1.5, zorder=4)
        k_ = s[s.is_candidate.astype(bool)]
        gs_ = [(x, y, lab, True) for x, y, lab in groups(k_["density"], k_["percentile_conservation"], k_["label"])]
        gs_ += [(r["density"], r["percentile_conservation"], r["label"], False) for _, r in r_.iterrows()]
        gs_.sort(key=lambda t: t[1])
        ly = spread_labels([g[1] for g in gs_], hi=108.0)
        pt_per_unit = 2.0                                  # ~ axes height in points / 105 percentile units
        for (x, y, lab, is_x), yl in zip(gs_, ly):
            if is_x:
                ax.scatter([x], [y], s=85, c=CAND, edgecolors="white", linewidths=0.8, zorder=6)
            moved = abs(yl - y) > 2.5
            ax.annotate(lab, (x, y), xytext=(10, (yl - y) * pt_per_unit), textcoords="offset points", ha="left",
                        va="center", fontsize=11, fontweight="bold" if is_x else "normal", style="normal" if is_x else "italic",
                        color=CAND if is_x else CTRL_TXT, zorder=7,
                        arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=0.8, shrinkA=1, shrinkB=4) if moved else None)
        ax.set_title(c, style="italic", fontsize=14, loc="left")
        ax.set_xlim(-2e-5, 1.5)
        ax.set_ylim(-4, 114)
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.set_xticks([0, 1e-4, 1e-2, 1])
        ax.set_xticklabels(["0", r"$10^{-4}$", r"$10^{-2}$", r"$10^{0}$"], fontsize=11)
        ax.tick_params(axis="y", labelsize=12)
        clean(ax)
    np.atleast_1d(axes)[0].set_ylabel("percentile of core genes\nat or below this diversity", fontsize=13)
    fig.supxlabel("segregating sites per analysable column", fontsize=14, y=-0.02)
    fig.tight_layout()
    save(fig, out, "fig3C_conservation")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc", default="qc/table_selection_pressure")
    ap.add_argument("--out", default="figures/fig3")
    ap.add_argument("--only", default="ABC", help="which panels to draw, e.g. B")
    a = ap.parse_args()
    q, out = Path(a.qc), Path(a.out)
    rd = lambda n: pd.read_csv(q / n, sep="\t")
    if "A" in a.only:
        panel_tajima(rd("tajimas_d_by_clade.tsv"), rd("tajimas_d_null_distribution.tsv"), out)
    if "B" in a.only:
        panel_omega(rd("dnds_extracted.tsv"), out)
    if "C" in a.only:
        panel_conservation(rd("conservation_percentile.tsv"), rd("tajimas_d_null_conservation.tsv"), out)


if __name__ == "__main__":
    main()
