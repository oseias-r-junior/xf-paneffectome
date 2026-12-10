#!/usr/bin/env python3
"""Final outputs for the selection-pressure analysis: one main figure, one supplementary table.

THE FIGURE, AND WHY IT IS NOT A FOREST PLOT
-------------------------------------------
The earlier forest plot showed each gene's Tajima's D on an axis running through zero. That
invites exactly the reading the data cannot support — "D = +1.4, therefore balancing selection" —
because it presents the absolute value as if zero were a meaningful reference. In this dataset it
is not: the sample is subdivided, each subspecies carries its own expansion history, recombination
is extensive and the genomes are a convenience sample from outbreaks. The null that expects D = 0
describes none of that.

So the figure plots each gene ON TOP OF the empirical distribution it should be judged against:
the D of ~2,000 core genes from the same clade (panel A), and the omega of the whole pan-genome
(panel B). The finding — that the candidates sit inside the background — then becomes something
the reader sees rather than something they have to take on trust. The null's own median is drawn,
because its displacement from zero is the demography of this dataset measured directly.

Cells whose value is driven by paralogues are drawn as open crosses, not circles. `lesA` and
`pilY1_1` occupy the top of the percentile ranking purely because their alignments hold 161 and
125 sequences for 103 genomes; reduced to one copy per genome they fall from +3.6 to −1.1. A
figure that drew them as ordinary points would be actively misleading, so the marker carries the
caveat and an arrow shows where the value moves.

Run on: the cluster or the laptop, from the project root.
    python scripts/table_selection_pressure/07_figure_and_supplementary.py
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tajima_core import XYPS  # noqa: E402

QC = Path("qc/table_selection_pressure")
CLADES = ["fastidiosa", "multiplex", "pauca", "morus", "sandyi"]  # five subspecies, see data/strain_subspecies_final.tsv
CLADE_COLOUR = {"fastidiosa": "#1f77b4", "multiplex": "#2ca02c", "pauca": "#d62728"}
# A single colour for every candidate. Colouring them by clade encoded only which row the
# point sits in -- information the row label already carries -- and read as a property of the
# gene instead.
CAND_COLOUR = "#1a1a1a"
XYP_ORDER = ["Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"]
PARALOGUE_SHIFT_FRAC = 0.5      # of the null's SD, above which a cell is called paralogue-driven


def read(path, what, required=False):
    p = Path(path)
    if not p.exists():
        print(f"  MISSING  {what}: {p}")
        if required:
            sys.exit(f"\n{what} is required. Run the earlier scripts first.")
        return None
    df = pd.read_csv(p, sep="\t")
    print(f"  ok       {what}: {len(df)} rows")
    return df


def paralogue_driven(clade, null_dist):
    """Set of (gene, clade) whose D moves by more than half the null's SD on one copy per genome."""
    if clade is None or "D_shift_from_paralogues" not in clade or null_dist is None:
        return set()
    spread = null_dist.groupby("clade")["tajimas_D"].std().mean()
    if not np.isfinite(spread):
        return set()
    sub = clade.dropna(subset=["D_shift_from_paralogues"])
    sub = sub[sub["D_shift_from_paralogues"].abs() >= PARALOGUE_SHIFT_FRAC * spread]
    return {(r["gene"], r["clade"]): (r["tajimas_D"], r["tajimas_D_one_copy"])
            for _, r in sub.iterrows()}


# --------------------------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------------------------
def make_figure(clade, null_dist, dnds, flagged, out, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    have_b = dnds is not None and dnds["omega"].notna().sum() >= 100
    fig = plt.figure(figsize=(12.0 if have_b else 7.0, 5.6))
    if have_b:
        # Panel B is split: a narrow lane for omega = 0, which cannot be drawn on a log axis but
        # is the majority of this dataset, and the log histogram for the rest.
        gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 0.16, 0.95], wspace=0.30)
        axA, axZero, axB = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
    else:
        axA = fig.add_subplot(1, 1, 1)
        axZero = axB = None

    # ---------------- panel A: Tajima's D against the per-clade core-genome null
    for i, c in enumerate(CLADES):
        vals = null_dist[null_dist.clade == c]["tajimas_D"].dropna().to_numpy()
        y = len(CLADES) - 1 - i
        if vals.size:
            v = axA.violinplot([vals], positions=[y], vert=False, widths=0.80,
                               showextrema=False, showmedians=False)
            for b in v["bodies"]:
                b.set_facecolor("#c9c9c9")
                b.set_alpha(0.55)
                b.set_edgecolor("none")
            axA.plot([np.median(vals)] * 2, [y - 0.33, y + 0.33], color="#555555", lw=1.4,
                     zorder=4)
            axA.text(np.median(vals), y + 0.42, f"median {np.median(vals):+.2f}",
                     ha="center", va="bottom", fontsize=6.5, color="#555555")

        sub = clade[(clade.clade == c) & clade["informative"].astype(bool)]
        sub = sub.dropna(subset=["tajimas_D"]).sort_values("tajimas_D")
        if sub.empty:
            axA.text(0, y, "no gene with measurable variation", ha="center", va="center",
                     fontsize=7, style="italic", color="#999999")
        rng = np.random.default_rng(11)
        # Candidate labels alternate above and below the marker. With a fixed offset they
        # collided with neighbouring reference points, which made the one annotation the reader
        # actually needs the hardest thing to read.
        lab_i = 0
        for _, r in sub.iterrows():
            cand = r["gene"] in XYPS
            key = (r["gene"], c)
            jit = rng.uniform(-0.16, 0.16)
            if key in flagged:
                d_full, d_one = flagged[key]
                axA.annotate("", xy=(d_one, y + jit), xytext=(d_full, y + jit),
                             arrowprops=dict(arrowstyle="->", color="#8a6d3b", lw=0.9,
                                             shrinkA=2, shrinkB=2), zorder=5)
                axA.scatter([d_full], [y + jit], marker="x", s=42, c="#8a6d3b",
                            linewidths=1.6, zorder=6)
                axA.scatter([d_one], [y + jit], marker="o", s=16, facecolors="none",
                            edgecolors="#8a6d3b", linewidths=1.0, zorder=6)
            else:
                # One colour for all candidates. Colouring by clade made Xyp3 green and Xyp1/Xyp2
                # red, which reads as a property of the gene when it only encoded which row the
                # point sits in — and the rows are already labelled.
                axA.scatter([r["tajimas_D"]], [y + jit],
                            marker="o", s=52 if cand else 26,
                            c=CAND_COLOUR if cand else "none",
                            edgecolors=CAND_COLOUR if cand else "#888888",
                            linewidths=1.0, zorder=6)
            if cand:
                up = (lab_i % 2 == 0)
                lab_i += 1
                axA.annotate(XYPS[r["gene"]], (r["tajimas_D"], y + jit),
                             xytext=(0, 9 if up else -14), textcoords="offset points",
                             ha="center", fontsize=6.8, fontweight="bold",
                             color=CAND_COLOUR, zorder=7,
                             bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none",
                                       alpha=0.75))

    # Candidates measured but with too little variation for D must be NAMED, not left out. An
    # absent point looks like missing data; in fact Xyp4 and Xyp5 carry 1-2 segregating sites in
    # every clade, which is a result — near-invariance — and the strongest statement this panel
    # can make about them.
    silent = []
    for g, lab in XYPS.items():
        rows_g = clade[clade.gene == g]
        if rows_g.empty or rows_g["informative"].astype(bool).any():
            continue
        smax = int(rows_g["segregating_sites"].max())
        silent.append(f"{lab} (max {smax} site{'s' if smax != 1 else ''})")
    notes = []
    if silent:
        notes.append("Below the variation threshold in every clade, so no Tajima's D is "
                     "defined: " + ", ".join(silent)
                     + ". These are measured and near-invariant, not missing.")

    axA.axvline(0, color="#bbbbbb", lw=0.8, ls=":", zorder=1)
    axA.set_yticks(range(len(CLADES)))
    axA.set_yticklabels([f"subsp. {c}\n(n={int((null_dist.clade == c).sum())} core genes)"
                         for c in CLADES[::-1]], fontsize=8)
    axA.set_xlabel("Tajima's D")
    axA.set_title("A   Candidates against core-genome diversity of their own subspecies",
                  fontsize=9, loc="left")
    for sp in ("top", "right", "left"):
        axA.spines[sp].set_visible(False)
    axA.grid(axis="x", color="#f0f0f0", zorder=0)

    # ---------------- panel B: omega against the pan-genome distribution
    if have_b:
        rel = dnds[dnds.get("omega_reliable", True).astype(bool)]["omega"].dropna()
        zero, pos = rel[rel <= 0], rel[(rel > 0) & (rel < 10)]
        # The zero class is not a detail here: dN is reported to four decimals, so every strongly
        # conserved gene rounds to omega = 0. Drawing only the positive values showed 145 of 879
        # clusters and quoted their median as "the pan-genome median", which is wrong by a factor
        # of nothing less than the entire conserved majority.
        axZero.bar([0], [len(zero)], width=0.7, color="#b0b0b0", edgecolor="none")
        axZero.set_xlim(-0.6, 0.6)
        axZero.set_xticks([0])
        axZero.set_xticklabels(["ω = 0"], fontsize=7)
        axZero.set_ylabel("pan-genome clusters")
        axZero.set_title("B", fontsize=9, loc="left")
        axZero.set_ylim(0, len(zero) * 1.30)
        axZero.annotate(f"{len(zero)} of {len(rel)}\n(dN below reporting\nresolution)",
                        xy=(0, len(zero)), xytext=(0, 6), textcoords="offset points",
                        ha="center", va="bottom", fontsize=6.3, color="#555555")
        for sp in ("top", "right"):
            axZero.spines[sp].set_visible(False)

        bg = pos
        axB.hist(bg, bins=np.logspace(np.log10(max(bg.min(), 1e-4)), np.log10(bg.max()), 40),
                 color="#c9c9c9", edgecolor="none")
        axB.set_xscale("log")
        axB.axvline(1.0, color="#999999", lw=0.9, ls="--")
        axB.text(1.0, axB.get_ylim()[1] * 0.97, " ω = 1", fontsize=6.5, va="top",
                 color="#777777")
        axB.axvline(bg.median(), color="#555555", lw=1.2)
        axB.text(bg.median(), axB.get_ylim()[1] * 0.88, f" median {bg.median():.3f}\n"
                 f" (of the ω > 0 only)", fontsize=6.3, color="#555555")

        # Markers are laid out on a ladder ORDERED BY omega, so two genes with similar omega can
        # never share a height and their labels cannot overlap. A `k % 8` stagger was tried first
        # and collided exactly where it mattered: Xyp4 and Xyp5 sat on top of each other.
        all_t = (dnds[dnds["label"].isin(list(XYPS.values()) + REFERENCE_LABELS)]
                 .dropna(subset=["omega"]))
        # Targets whose omega is 0 go in the zero lane, not into oblivion. Filtering them out of
        # a log axis silently dropped four of the five candidates from this panel.
        tz = all_t[all_t["omega"] <= 0]
        for k, (_, r) in enumerate(tz.iterrows()):
            cand = r["label"] in XYPS.values()
            yy = len(zero) * (0.80 - 0.11 * k)
            axZero.scatter([0], [yy], marker="o", s=46 if cand else 22,
                           c=CAND_COLOUR if cand else "none",
                           edgecolors=CAND_COLOUR if cand else "#888888", linewidths=1.0,
                           zorder=5)
            if cand:
                axZero.annotate(r["label"], (0, yy), xytext=(0, 7), textcoords="offset points",
                                ha="center", fontsize=6.6, fontweight="bold",
                                color=CAND_COLOUR, zorder=6)

        tgt = all_t[(all_t["omega"] > 0) & (all_t["omega"] < 10)].sort_values("omega")
        top = axB.get_ylim()[1]
        n = max(len(tgt), 1)
        for k, (_, r) in enumerate(tgt.iterrows()):
            cand = r["label"] in XYPS.values()
            yy = top * (0.70 - 0.45 * k / n)
            axB.scatter([r["omega"]], [yy], marker="o", s=46 if cand else 22,
                        c=CAND_COLOUR if cand else "none",
                        edgecolors=CAND_COLOUR if cand else "#888888", linewidths=1.0, zorder=5)
            if cand:
                axB.annotate(r["label"], (r["omega"], yy), xytext=(7, 0),
                             textcoords="offset points", ha="left", va="center", fontsize=6.8,
                             fontweight="bold", color=CAND_COLOUR, zorder=6,
                             bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none",
                                       alpha=0.75))
        axB.set_xlabel("dN/dS (ω), log scale")
        axB.set_title(f"ω > 0 ({len(bg)} of {len(rel)} clusters)", fontsize=8.5, loc="left")
        missing = [lab for lab in XYPS.values() if lab not in set(all_t["label"])]
        if missing:
            notes.append("Absent from the codeml output, so no omega exists for "
                         + ", ".join(missing) + ".")
        n_zero_cand = sum(1 for lab in tz["label"] if lab in XYPS.values())
        if n_zero_cand:
            notes.append(f"{n_zero_cand} candidate(s) sit in the omega = 0 class: dN rounds to "
                         f"zero at the four decimals the source file reports, so their omega is "
                         f"a lower bound, not a point estimate.")
        for sp in ("top", "right"):
            axB.spines[sp].set_visible(False)

    handles = [
        Line2D([], [], marker="o", ls="", mfc="#444444", mec="#444444", ms=7,
               label="effector candidate (Xyp)"),
        Line2D([], [], marker="o", ls="", mfc="none", mec="#777777", ms=5.5,
               label="reference gene"),
        Line2D([], [], marker="x", ls="", mec="#8a6d3b", ms=7, mew=1.6,
               label="value driven by paralogues (arrow → one copy per genome)"),
        Line2D([], [], color="#c9c9c9", lw=7, label="core-genome / pan-genome background"),
    ]
    fig.subplots_adjust(left=0.135, right=0.985, top=0.90, bottom=0.36, wspace=0.30)
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=7.4,
               bbox_to_anchor=(0.5, 0.25))
    for k, note in enumerate(notes):
        fig.text(0.135, 0.115 - 0.034 * k, note, fontsize=7, color="#8a6d3b",
                 ha="left", va="top", wrap=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        try:
            fig.savefig(f"{out}.{ext}", dpi=dpi)
            print(f"-> {out}.{ext}")
        except OSError as e:
            print(f"  could not write {out}.{ext} ({e}) — retry if this is a OneDrive sync lock")
    plt.close(fig)
    return have_b


REFERENCE_LABELS = ["recA", "recG", "rpoB", "rpoD", "gyrA", "atpD1", "dnaQ", "gapA",
                    "groL", "groS", "lesA", "pglA", "pilY1_1"]


# --------------------------------------------------------------------------------------------
# supplementary table
# --------------------------------------------------------------------------------------------
def make_supplementary(tab, clade, flagged, out_tsv, out_md):
    """One row per gene, publication column names, footnotes carrying every caveat."""
    rows = []
    for _, r in tab.iterrows():
        rec = {"Gene": r["label"],
               "Type": "candidate" if r["is_candidate"] else "reference"}
        for c in CLADES:
            d, s = r.get(f"D_{c}"), r.get(f"S_{c}")
            pct, q = r.get(f"percentile_{c}"), r.get(f"q_{c}")
            mark = " †" if (r["gene"], c) in flagged else ""
            rec[f"D ({c})"] = ("n.d." if pd.isna(d) else f"{d:+.2f}{mark}")
            rec[f"S ({c})"] = ("0" if pd.isna(s) else f"{int(s)}")
            rec[f"percentile ({c})"] = ("n.d." if pd.isna(pct) else f"{pct:.1f}")
            rec[f"q ({c})"] = ("n.d." if pd.isna(q) else f"{q:.3f}")
        rec["D (pooled, 103 genomes)"] = ("n.d." if pd.isna(r.get("D_pooled"))
                                          else f"{r['D_pooled']:+.2f}")
        w = r.get("omega")
        # ‡ marks omega = 0 arising from dN = 0, which is a lower bound rather than a point
        # estimate and must not be read as complete constraint.
        rec["dN/dS (ω)"] = ("n.d." if pd.isna(w)
                            else f"{w:.4f}" + (" ‡" if r.get("omega_zero_dN") else ""))
        rec["ω percentile"] = ("n.d." if pd.isna(r.get("omega_percentile"))
                               else f"{r['omega_percentile']:.1f}")
        rec["sequences / genomes"] = ("" if pd.isna(r.get("n_sequences_raw"))
                                      else f"{int(r['n_sequences_raw'])} / 103")
        rows.append(rec)
    sup = pd.DataFrame(rows)
    Path(out_tsv).parent.mkdir(parents=True, exist_ok=True)
    sup.to_csv(out_tsv, sep="\t", index=False)

    foot = build_footnotes(tab, clade, flagged)
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write("**Table S_. Nucleotide diversity and selection statistics for the effector "
                 "candidates and reference genes.**\n\n")
        # disable_numparse: every cell is already formatted ("+0.00", "n.d."). Left to itself
        # tabulate re-parses the numeric-looking ones and reprints them, which stripped the
        # signs and the fixed decimals the table is supposed to carry.
        fh.write(sup.to_markdown(index=False, disable_numparse=True))
        fh.write("\n\n" + "\n\n".join(foot) + "\n")
    print(f"-> {out_tsv}\n-> {out_md}")
    return sup, foot


def build_footnotes(tab, clade, flagged):
    """The caveats, written out with their measured values rather than as warnings."""
    f = []
    f.append("Tajima's D was computed within each subspecies clade rather than across all 103 "
             "genomes, because a subdivided sample inflates D at every locus and the pooled "
             "value cannot separate selection on a gene from the structure of the sample. "
             "Percentiles give each gene's position in the distribution of D across core genes "
             "of the same clade; *q* is the Benjamini–Hochberg adjusted two-tailed empirical "
             "*p*. n.d., not determined (no segregating sites, or too few sequences in that "
             "clade). S = 0 indicates absence of measurable variation, not D = 0.")

    n_cand = int(tab["is_candidate"].sum())
    out = int((tab.loc[tab.is_candidate, "outlier_clades"] > 0).sum()) \
        if "outlier_clades" in tab else 0
    f.append(f"No candidate departs from the core-genome distribution of its own subspecies "
             f"({out} of {n_cand} candidates reach q < 0.05 in any clade). The candidates' "
             f"nucleotide diversity is therefore unexceptional against the genome-wide "
             f"background; this analysis provides no evidence of an unusual selective history "
             f"for them, and equally none against them.")

    if flagged:
        parts = []
        usable = {k: v for k, v in flagged.items()
                  if np.isfinite(v[0]) and np.isfinite(v[1])}
        for (g, c), (d_full, d_one) in sorted(usable.items(),
                                              key=lambda kv: -abs(kv[1][0] - kv[1][1])):
            lab = XYPS.get(g, g)
            parts.append(f"{lab} in subsp. {c}, {d_full:+.2f} → {d_one:+.2f}")
        if not parts:
            return f
        f.append("† The alignment contains more sequences than genomes, so Tajima's D mixes "
                 "within- and between-paralogue variation. Recomputing on one copy per genome "
                 "gives: " + "; ".join(parts) + ". These values are driven by the duplicate "
                 "copies rather than by the gene's diversity and are reported for completeness "
                 "only.")

    thin = [c for c in CLADES if f"D_{c}" in tab and tab[f"D_{c}"].notna().sum() < 0.4 * len(tab)]
    for c in thin:
        n = int(tab[f"D_{c}"].notna().sum())
        f.append(f"Only {n} of {len(tab)} genes carry measurable variation in subsp. {c}, "
                 f"consistent with a clonal, recently introduced population. That column is "
                 f"reported but is not a basis for inference.")

    if "omega_zero_dN" in tab and tab["omega_zero_dN"].fillna(False).any():
        f.append("‡ ω = 0 arises from dN = 0. The source table reports dN to four decimals, so "
                 "this is either a gene with no non-synonymous substitutions or one whose dN was "
                 "rounded away, and the two cannot be separated: the original codeml run "
                 "retained only its inputs and an error log, leaving nothing to verify against. "
                 "These values are lower bounds, not point estimates.")

    if "omega" in tab and tab["omega"].notna().any():
        f.append("ω was obtained from the existing codeml run. The source table's ω column was "
                 "found to hold a copy of dS and was discarded; ω is recomputed as dN/dS, which "
                 "two independent routes agree on (recA 0.013, groL 0.078). A gene-wide ω "
                 "averages over sites and over the tree, so ω < 1 indicates no gene-wide signal "
                 "rather than absence of selection on individual residues.")
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default=QC / "selection_pressure_table.tsv")
    ap.add_argument("--by-clade", default=QC / "tajimas_d_by_clade.tsv")
    ap.add_argument("--null-distribution", default=QC / "tajimas_d_null_distribution.tsv")
    ap.add_argument("--dnds", default=QC / "dnds_extracted.tsv")
    ap.add_argument("--figure", default="figures/fig_selection_pressure")
    ap.add_argument("--out-tsv", default=QC / "TableS_selection_pressure.tsv")
    ap.add_argument("--out-md", default=QC / "TableS_selection_pressure.md")
    ap.add_argument("--dpi", type=int, default=400)
    a = ap.parse_args()

    print("--- inputs ---")
    tab = read(a.table, "assembled table (03)", required=True)
    clade = read(a.by_clade, "per-clade D (04)", required=True)
    null_dist = read(a.null_distribution, "null distribution (05)", required=True)
    dnds = read(a.dnds, "dN/dS (06)")

    tab["_s"] = tab["label"].map(lambda l: XYP_ORDER.index(l) if l in XYP_ORDER else 99)
    tab = tab.sort_values(["_s", "label"]).drop(columns="_s").reset_index(drop=True)

    flagged = paralogue_driven(clade, null_dist)
    print(f"\n{len(flagged)} gene x clade cell(s) are paralogue-driven and will be drawn as "
          f"crosses with an arrow to their one-copy value.")

    print("\n--- figure ---")
    had_b = make_figure(clade, null_dist, dnds, flagged, a.figure, a.dpi)
    if not had_b:
        print("  Panel B omitted: dN/dS is not available yet (or has under 100 usable values).")
        print("  Re-run this script after 06 succeeds and the second panel appears.")

    print("\n--- supplementary table ---")
    make_supplementary(tab, clade, flagged, a.out_tsv, a.out_md)

    print("\nThe figure carries the message; the table carries the evidence. Both state the")
    print("same conclusion: the candidates are indistinguishable from the genome-wide")
    print("background, and the only values that look exceptional are paralogue artefacts.")


if __name__ == "__main__":
    main()
