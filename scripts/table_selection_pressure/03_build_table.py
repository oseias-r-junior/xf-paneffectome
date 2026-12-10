#!/usr/bin/env python3
"""Assemble the selection-pressure table from the four analyses, with their caveats attached.

Inputs (each optional — the table is built from whatever exists, and says what is missing):
  01  qc/table_selection_pressure/tajimas_d_recomputed.tsv   Tajima's D, 103 genomes pooled
  04  qc/table_selection_pressure/tajimas_d_by_clade.tsv     Tajima's D within each subspecies
  05  qc/table_selection_pressure/tajimas_d_null_targets.tsv percentile vs core-genome null
  06  qc/table_selection_pressure/dnds_extracted.tsv         omega from the existing codeml run
  --  mkado_input/mkado_results.csv                          MK test, if it has been run

WHY THE POOLED COLUMN IS NOT THE HEADLINE
-----------------------------------------
Pooled Tajima's D was positive for 17 of 18 genes, candidates and housekeeping alike. That is what
population subdivision does to D, so the pooled column cannot carry a selection claim and is kept
only as the quantity the earlier draft reported, now correct. The per-clade values and the
empirical percentile are what the reader should be looking at, so they are placed first.

PARALOGUES — the decision taken was to REPORT WITH A CAVEAT, not to drop. Eight alignments hold
more sequences than genomes (lesA 161, pilY1_1 125, pglA 115, gyrA 105, and rpoB/groL/recG/Xyp4 at
104). The caveat is made quantitative: script 04 recomputes D on a one-copy-per-genome subset, and
the shift is carried into `paralogue_note` so the footnote can state how much the duplication
actually moves the number rather than just warning that it might.

Run on: laptop or cluster, from the project root.
    python scripts/table_selection_pressure/03_build_table.py
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tajima_core import XYPS, norm_gene  # noqa: E402

QC = Path("qc/table_selection_pressure")
CLADES = ["fastidiosa", "multiplex", "pauca"]
XYP_ORDER = ["Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"]


def read(path, what):
    p = Path(path)
    if not p.exists():
        print(f"  MISSING  {what}: {p}")
        return None
    df = pd.read_csv(p, sep="\t" if p.suffix in (".tsv", ".txt") else ",")
    print(f"  ok       {what}: {len(df)} rows")
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pooled", default=QC / "tajimas_d_recomputed.tsv")
    ap.add_argument("--by-clade", default=QC / "tajimas_d_by_clade.tsv")
    ap.add_argument("--null", default=QC / "tajimas_d_null_targets.tsv")
    ap.add_argument("--null-distribution", default=QC / "tajimas_d_null_distribution.tsv",
                    help="The null itself, needed to scale the paralogue shift against the "
                         "spread of core-genome D")
    ap.add_argument("--dnds", default=QC / "dnds_extracted.tsv")
    ap.add_argument("--mkado", default="mkado_input/mkado_results.csv")
    ap.add_argument("--out", default=QC / "selection_pressure_table.tsv")
    ap.add_argument("--figure", default="figures/selection_pressure.png")
    a = ap.parse_args()

    print("--- inputs ---")
    pooled = read(a.pooled, "01 pooled Tajima's D")
    clade = read(a.by_clade, "04 Tajima's D by clade")
    null = read(a.null, "05 empirical percentile")
    null_dist = read(a.null_distribution, "05 null distribution")
    dnds = read(a.dnds, "06 dN/dS")
    mk = read(a.mkado, "MK test")
    if pooled is None and clade is None:
        sys.exit("\nNeither Tajima's D table exists — run 01 and 04 first.")

    # Normalise keys everywhere before joining: the codeml output carries Roary's fasta suffix
    # (`recA.fa`) while the alignments use the bare name, and joining them unnormalised silently
    # produced two separate rows for every reference gene on the first real run.
    for df in (pooled, clade, null, dnds):
        if df is not None and "gene" in df:
            df["gene"] = df["gene"].astype(str).map(norm_gene)

    # Spine: the genes this table is ABOUT — the candidates and their reference genes, i.e. what
    # the Tajima's D analyses cover. The dN/dS output spans the whole pan-genome (3169 clusters);
    # unioning it in turned the table into a 3187-row dump of the genome with two sparse columns.
    # Those genome-wide values are not discarded, they become the background `omega_percentile`
    # below, which is the only thing a single gene's omega can be judged against anyway.
    genes = set()
    for df in (pooled, clade, null):
        if df is not None and "gene" in df:
            genes |= set(df["gene"].astype(str))
    if not genes and dnds is not None:
        sys.exit("Only the dN/dS table exists. Run 01 and 04 first — without them there is no "
                 "target gene set,\nand the table would just be a dump of the whole pan-genome.")
    tab = pd.DataFrame({"gene": sorted(genes)})
    tab["label"] = tab["gene"].map(lambda g: XYPS.get(g, g))
    tab["is_candidate"] = tab["gene"].isin(XYPS)

    # ---- per-clade D and percentile, one column per clade
    if clade is not None:
        for c in CLADES:
            s = clade[clade.clade == c].set_index("gene")
            tab[f"D_{c}"] = tab["gene"].map(s["tajimas_D"])
            tab[f"S_{c}"] = tab["gene"].map(s["segregating_sites"])
            if "informative" in s:
                tab[f"informative_{c}"] = tab["gene"].map(s["informative"]).fillna(False)
        # Blank out D where the clade had too little variation to support it.
        for c in CLADES:
            if f"informative_{c}" in tab:
                tab.loc[~tab[f"informative_{c}"].astype(bool), f"D_{c}"] = np.nan

    if null is not None:
        for c in CLADES:
            s = null[null.clade == c].set_index("gene")
            tab[f"percentile_{c}"] = tab["gene"].map(s["percentile"])
            if "p_bh" in s:
                tab[f"q_{c}"] = tab["gene"].map(s["p_bh"])
        qcols = [f"q_{c}" for c in CLADES if f"q_{c}" in tab]
        if qcols:
            tab["outlier_clades"] = tab[qcols].lt(0.05).sum(axis=1)

    # ---- pooled D, kept but demoted
    if pooled is not None:
        s = pooled.set_index("gene")
        tab["D_pooled"] = tab["gene"].map(s["tajimas_D"])
        tab["n_sequences_raw"] = tab["gene"].map(s.get("n_sequences_raw"))
        tab["has_paralogues"] = tab["gene"].map(s.get("more_seqs_than_genomes")).fillna(False)
    else:
        tab["has_paralogues"] = False

    # ---- paralogue caveat, quantified from 04's one-copy recomputation
    tab["paralogue_note"] = ""
    if clade is not None and "D_shift_from_paralogues" in clade:
        sh = (clade.dropna(subset=["D_shift_from_paralogues"])
                   .groupby("gene")["D_shift_from_paralogues"]
                   .agg(lambda v: v.abs().max()))
        for g, v in sh.items():
            n = tab.index[tab.gene == g]
            if len(n):
                extra = ""
                if "n_sequences_raw" in tab:
                    raw = tab.loc[n[0], "n_sequences_raw"]
                    if pd.notna(raw):
                        extra = f"{int(raw)} sequences for 103 genomes; "
                tab.loc[n, "paralogue_note"] = (
                    f"{extra}reducing to one copy per genome shifts D by at most {v:.3f}")
    tab.loc[tab["has_paralogues"].astype(bool) & (tab["paralogue_note"] == ""),
            "paralogue_note"] = "more sequences than genomes; shift not quantified"

    # ---- dN/dS
    if dnds is not None:
        s = dnds.set_index("gene")
        tab["omega"] = tab["gene"].map(s["omega"])
        for col in ("dN", "dS"):
            if col in s:
                tab[col] = tab["gene"].map(s[col])
        if "omega_zero_dN" in s:
            tab["omega_zero_dN"] = tab["gene"].map(s["omega_zero_dN"]).fillna(False)
        if "omega_reliable" in s:
            tab["omega_reliable"] = tab["gene"].map(s["omega_reliable"])
            tab.loc[tab["omega_reliable"] == False, "omega"] = np.nan  # noqa: E712
        tab["omega_status"] = np.where(tab["omega"].notna(), "estimated",
                                       "not in the codeml output (not a result)")

        # Where each gene's omega sits in the pan-genome-wide distribution. Same logic as the
        # Tajima percentile: an absolute omega of 0.38 means little on its own, but "the 8th
        # percentile of the pan-genome" is a statement about this gene relative to the rest.
        bg = dnds
        if "omega_reliable" in bg:
            bg = bg[bg["omega_reliable"].astype(bool)]
        bg = bg["omega"].dropna().to_numpy()
        if bg.size >= 100:
            tab["omega_percentile"] = tab["omega"].map(
                lambda w: round(float((bg < w).mean() * 100), 1) if pd.notna(w) else np.nan)
            print(f"  omega background: {bg.size} pan-genome clusters, "
                  f"median {np.median(bg):.3f}")

    if mk is not None:
        key = "gene" if "gene" in mk else ("locus_tag" if "locus_tag" in mk else None)
        if key:
            tab = tab.merge(mk.rename(columns={key: "gene"}), on="gene", how="left")

    # Candidates first, in Xyp order, then references alphabetically.
    tab["_sort"] = tab["label"].map(lambda l: XYP_ORDER.index(l) if l in XYP_ORDER else 99)
    tab = tab.sort_values(["_sort", "label"]).drop(columns="_sort").reset_index(drop=True)

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    tab.to_csv(a.out, sep="\t", index=False)

    # ---------------------------------------------------------------- display
    cols = ["label"]
    cols += [f"D_{c}" for c in CLADES if f"D_{c}" in tab]
    cols += [f"percentile_{c}" for c in CLADES if f"percentile_{c}" in tab]
    cols += [c for c in ("D_pooled", "omega", "omega_percentile") if c in tab]
    print("\n--- selection-pressure table ---")
    # Columns are forced to float and NaN printed as a dash. An all-NaN column (subsp. fastidiosa
    # is routinely all-NaN here) stays object dtype otherwise, and pandas then runs it into its
    # neighbour with no separator — the first run printed "NaN34.7" as a single token.
    disp = tab[cols].copy()
    for c in cols:
        if c != "label":
            disp[c] = pd.to_numeric(disp[c], errors="coerce").astype(float).round(3)
    print(disp.to_string(index=False, na_rep="  .", float_format=lambda v: f"{v:.3g}"))

    print("\n--- what this table does and does not say ---")
    # Coverage per clade, because a near-empty column is not a null result, it is no measurement.
    for c in CLADES:
        col = f"D_{c}"
        if col in tab:
            n = int(tab[col].notna().sum())
            print(f"  subsp. {c:<11s}: {n}/{len(tab)} genes have a usable D", end="")
            if n < 0.4 * len(tab):
                print(" — too few to read this column as evidence of anything. In a clonal,"
                      "\n                        recently introduced subspecies most genes carry"
                      " no variation at all;\n                        S = 0 means unmeasured, not"
                      " D = 0.")
            else:
                print()
    if "outlier_clades" in tab:
        cand = tab[tab.is_candidate]
        n = int((cand["outlier_clades"] > 0).sum()) if len(cand) else 0
        print(f"  {n}/{len(cand)} candidates are outliers against their clade's core genome "
              f"(q < 0.05 in at least one clade).")
        if n == 0:
            print("  Report as: the candidates' nucleotide diversity is indistinguishable from")
            print("  the core genome of their own subspecies. This is an absence of signal on")
            print("  one axis, not evidence against the candidates; the secretome, transcriptome")
            print("  and structural lines are what support them.")
    else:
        print("  No empirical percentile available (run 05), so there is no calibrated test here")
        print("  — only descriptive D values that a subdivided sample makes hard to interpret.")
    if "omega" in tab:
        nz = tab["omega"].notna().sum()
        hi = int((tab["omega"] > 1).sum())
        print(f"  omega available for {nz}/{len(tab)} genes; {hi} above 1. A gene-wide omega "
              f"below 1\n  is the norm and does not exclude selection on a few residues.")
    par = tab[tab["paralogue_note"] != ""]
    if len(par):
        print(f"\n  {len(par)} gene(s) carry the paralogue caveat (reported, not dropped):")
        for _, r in par.iterrows():
            print(f"    {r.label}: {r.paralogue_note}")

    flag_paralogue_driven(tab, clade, null_dist)

    make_figure(tab, a.figure)
    print(f"\n-> {a.out}")


def flag_paralogue_driven(tab, clade, null):
    """Name the cells whose percentile would not survive removing the duplicate copies.

    This exists because of what the real data showed on the first full run: the two genes at the
    top of the percentile ranking, `lesA` (161 sequences for 103 genomes) and `pilY1_1` (125),
    are also the two with the most paralogues, and recomputing pilY1_1 in subsp. fastidiosa on one
    copy per genome moved D from +3.6 to -1.1. The median shift across all duplicated cells was
    0.046 — negligible — but the maximum was 4.7, and it landed exactly where the result looked
    interesting. A median is the wrong summary for a caveat whose whole danger is concentration.

    So rather than leave the reader to cross-reference two columns, each cell where the shift is
    large relative to the null's own spread is named, with the percentile it would otherwise be
    quoted at.
    """
    if clade is None or "D_shift_from_paralogues" not in clade:
        return
    spread = (null.groupby("clade")["tajimas_D"].std().mean()
              if null is not None and "tajimas_D" in null else np.nan)
    if not np.isfinite(spread):
        return

    hits = []
    for _, r in clade.dropna(subset=["D_shift_from_paralogues"]).iterrows():
        shift = abs(r["D_shift_from_paralogues"])
        if shift < 0.5 * spread:
            continue
        row = tab[tab.gene == r["gene"]]
        pct = row[f"percentile_{r['clade']}"].iloc[0] if len(row) else np.nan
        hits.append((r.get("label", r["gene"]), r["clade"], r["tajimas_D"],
                     r["tajimas_D_one_copy"], shift, pct))

    print(f"\n--- percentiles that rest on paralogues (null spread = {spread:.2f}) ---")
    if not hits:
        print("  None: every duplicated cell shifts by less than half the null's spread when")
        print("  reduced to one copy per genome, so the caveat is real but numerically minor.")
        return
    for lab, cl, d, d1, sh, pct in sorted(hits, key=lambda h: -h[4]):
        pcts = f"{pct:5.1f}" if np.isfinite(pct) else "  n/a"
        print(f"  {lab:<10s} {cl:<11s} D {d:+.2f} -> {d1:+.2f} on one copy "
              f"(shift {sh:.2f})   percentile {pcts}")
    print("  For these cells the duplicate copies, not the gene's diversity, drive the value.")
    print("  Do not quote their percentile as a result. Either reduce the alignment to one copy")
    print("  per genome, or state in the footnote that the value is paralogue-driven — the shift")
    print("  above is the number that footnote should carry.")


def make_figure(tab, path):
    """Forest plot of per-clade D, candidates highlighted, with the null band behind it."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n  matplotlib unavailable — table written, figure skipped.")
        return

    dcols = [f"D_{c}" for c in CLADES if f"D_{c}" in tab]
    if not dcols:
        print("\n  No per-clade D columns — figure skipped (run 04).")
        return
    sub = tab[tab[dcols].notna().any(axis=1)].copy()
    if sub.empty:
        print("\n  Nothing informative to plot.")
        return

    colours = {"fastidiosa": "#1f77b4", "multiplex": "#2ca02c", "pauca": "#d62728"}
    offs = {c: (i - 1) * 0.22 for i, c in enumerate(CLADES)}
    fig, ax = plt.subplots(figsize=(7.2, max(3.5, 0.42 * len(sub))))
    y = np.arange(len(sub))[::-1]

    for c in CLADES:
        col = f"D_{c}"
        if col not in sub:
            continue
        ax.scatter(sub[col], y + offs[c], s=34, color=colours[c],
                   edgecolor="white", linewidth=0.6, label=f"subsp. {c}", zorder=3)

    ax.axvline(0, color="#999999", lw=0.9, ls="--", zorder=1)
    ax.set_yticks(y)
    # The paralogue dagger is part of the tick label rather than a separate annotation: placing it
    # at the axis edge collided with the gene names, and a caveat that overlaps the thing it
    # qualifies is worse than no caveat.
    ax.set_yticklabels([(f"$\\bf{{{l}}}$" if cand else l) + ("  †" if note else "")
                        for l, cand, note in zip(sub["label"], sub["is_candidate"],
                                                 sub["paralogue_note"])])
    ax.set_xlabel("Tajima's D within subspecies clade")
    ax.set_title("Selection-pressure summary — bold = effector candidates, "
                 "† = alignment contains paralogues\n"
                 "D is computed within each subspecies; see the table for the percentile "
                 "against the core genome",
                 fontsize=8.5, loc="left", pad=26)
    # Legend above the axes: inside it covered the lowest rows of data.
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="lower center",
              bbox_to_anchor=(0.5, 1.0), borderaxespad=0.6)
    ax.grid(axis="x", color="#eeeeee", zorder=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    try:
        fig.savefig(path, dpi=300)
        print(f"-> {path}")
    except OSError as e:          # OneDrive occasionally holds a lock on the target
        print(f"  could not write {path} ({e}); retry once more if it is a sync lock")
    plt.close(fig)


if __name__ == "__main__":
    main()
