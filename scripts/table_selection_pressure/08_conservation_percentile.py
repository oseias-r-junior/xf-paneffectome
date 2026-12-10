#!/usr/bin/env python3
"""Are the candidates unusually CONSERVED? A quantified test, replacing an absence with a number.

WHY THIS EXISTS
---------------
The Tajima's D analysis returned nothing for Xyp4 and Xyp5 and little for the rest, because they
carry 1-2 segregating sites across 103 genomes. Reported that way it reads as missing data. It is
not: near-invariance is the strongest statement this dataset makes about them, and in subsp.
multiplex — where most core genes do carry measurable diversity — it is a claim that can be
tested rather than asserted.

So this script asks the question the D analysis could not: where does each candidate sit in the
distribution of *diversity* across core genes of the same clade? A low percentile is unusual
conservation, which is evidence in the candidates' favour, not against them.

TWO THINGS THIS GETS RIGHT THAT A NAIVE VERSION WOULD NOT
---------------------------------------------------------
1. **The background must include invariant genes.** The D null (`..._distribution.tsv`) holds only
   genes with a defined D, i.e. genes that vary. Comparing a near-invariant candidate against a
   background of variable genes would guarantee a low percentile and prove nothing. This script
   reads `..._conservation.tsv`, which script 05 writes from the same scan and which keeps every
   gene, S = 0 included.

2. **Raw S is not comparable between genes.** A 4 kb gene has more opportunity to vary than a
   300 bp one, so counts must be turned into a density: segregating sites per analysable column.
   Comparing raw counts would mostly rank genes by length.

WHAT A LOW PERCENTILE DOES AND DOES NOT MEAN. It means the gene is more conserved than most core
genes of its subspecies — a reasonable prior for functional constraint, and therefore mild support
for a protein doing something that cannot tolerate change. It does NOT identify an effector: the
most conserved genes in any genome are ribosomal and metabolic. And it is a within-species
statement about a clonal pathogen, so it speaks to constraint inside X. fastidiosa, not to
conservation across species (that is Figure 4's question).

Run on: the cluster, from the project root. Requires 05 to have been re-run so that
`..._conservation.tsv` exists.
    python scripts/table_selection_pressure/08_conservation_percentile.py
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--conservation", default=QC / "tajimas_d_null_conservation.tsv")
    ap.add_argument("--by-clade", default=QC / "tajimas_d_by_clade.tsv")
    ap.add_argument("--out", default=QC / "conservation_percentile.tsv")
    ap.add_argument("--figure", default="figures/fig_conservation_percentile")
    ap.add_argument("--min-background", type=int, default=100)
    ap.add_argument("--dpi", type=int, default=400)
    a = ap.parse_args()

    cons = Path(a.conservation)
    if not cons.exists():
        sys.exit(
            f"Not found: {cons}\n\n"
            "This file is written by 05_tajimas_d_genomewide_null.py, but only by the current\n"
            "version — earlier runs wrote the D null alone, which excludes every invariant gene\n"
            "and so cannot serve as a conservation background. Re-run 05:\n\n"
            "  python scripts/table_selection_pressure/05_tajimas_d_genomewide_null.py \\\n"
            "      --roary-aln-dir roary_out/pan_genome_sequences \\\n"
            "      --target-aln-dir data/table_selection_pressure/snp_analysis/snp_analysis \\\n"
            "      --threads 16")
    bg = pd.read_csv(cons, sep="\t")
    tgt = pd.read_csv(a.by_clade, sep="\t")
    print(f"background: {len(bg)} gene x clade values from {bg.gene.nunique()} core genes")
    print(f"targets   : {len(tgt)} gene x clade values from {tgt.gene.nunique()} genes\n")

    for df in (bg, tgt):
        df["density"] = np.where(df["columns_analysable"] > 0,
                                 df["segregating_sites"] / df["columns_analysable"], np.nan)

    rows = []
    for c in CLADES:
        b = bg[(bg.clade == c) & bg["density"].notna()]["density"].to_numpy()
        if b.size < a.min_background:
            print(f"  {c}: background has only {b.size} genes — skipped")
            continue
        n_inv = int((b == 0).sum())
        print(f"  {c:<11s}: {b.size} core genes, {n_inv} ({n_inv / b.size:.0%}) with no "
              f"variation; median density {np.median(b):.5f}")
        for _, r in tgt[(tgt.clade == c) & tgt["density"].notna()].iterrows():
            d = r["density"]
            # One-sided: what fraction of core genes are at least as conserved as this one?
            # Ties matter enormously here — with many invariant genes, "<=" and "<" differ by
            # tens of percent — so both are reported and the midpoint is used for ranking.
            le = float((b <= d).mean() * 100)
            lt = float((b < d).mean() * 100)
            rows.append(dict(
                gene=r["gene"], label=XYPS.get(r["gene"], r["gene"]), clade=c,
                is_candidate=r["gene"] in XYPS,
                segregating_sites=int(r["segregating_sites"]),
                columns_analysable=int(r["columns_analysable"]),
                density=round(d, 6),
                percentile_conservation=round((le + lt) / 2, 1),
                pct_at_least_as_conserved=round(lt, 1),
                background_genes=b.size,
                background_invariant_pct=round(n_inv / b.size * 100, 1)))

    if not rows:
        sys.exit("\nNothing could be placed. Check that 04 and 05 ran on the same gene set.")
    out = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)

    print("\n--- where each gene sits in the diversity distribution of its clade ---")
    print("    (low percentile = more conserved than most core genes)")
    piv = out.pivot_table(index="label", columns="clade", values="percentile_conservation")
    piv["candidate"] = [lab in XYPS.values() for lab in piv.index]
    print(piv.round(1).sort_values("candidate", ascending=False).to_string())

    verdict(out)
    make_figure(out, bg, a.figure, a.dpi)
    print(f"\n-> {a.out}")


def verdict(out):
    """State plainly whether the candidates are more conserved than the genome, or not."""
    print("\n--- reading ---")
    cand = out[out.is_candidate]
    ref = out[~out.is_candidate]
    if cand.empty:
        print("  No candidate placed.")
        return
    try:
        from scipy.stats import mannwhitneyu
        p = mannwhitneyu(cand["percentile_conservation"],
                         ref["percentile_conservation"])[1] if len(ref) >= 2 else np.nan
    except ImportError:
        p = np.nan

    med = cand["percentile_conservation"].median()
    print(f"  candidates: median percentile {med:.1f} "
          f"({cand['percentile_conservation'].min():.1f}-"
          f"{cand['percentile_conservation'].max():.1f}, n={len(cand)})")
    if not ref.empty:
        print(f"  reference : median percentile "
              f"{ref['percentile_conservation'].median():.1f} (n={len(ref)})")
    if np.isfinite(p):
        print(f"  Mann-Whitney candidates vs reference: p = {p:.3f}")

    if med <= 25:
        print("\n  The candidates sit in the most conserved quartile of the core genome of their")
        print("  own subspecies. That is a quantified statement of unusual constraint, and it is")
        print("  the form the 'no Tajima's D could be computed' result should take in the paper:")
        print("  not absent data, but diversity too low to measure — measured.")
        print("  State it as constraint, not as effector evidence: the most conserved genes in")
        print("  any genome are ribosomal and metabolic ones.")
    elif med >= 75:
        print("\n  The candidates are among the MORE diverse core genes, not the more conserved.")
        print("  The near-absence of Tajima's D for them is then about alignment length or")
        print("  sample size rather than constraint — check `columns_analysable` before")
        print("  describing them as conserved anywhere in the manuscript.")
    else:
        print("\n  The candidates are unremarkable: neither unusually conserved nor unusually")
        print("  diverse against their clade's core genome. The low segregating-site counts")
        print("  reflect how little variation this species carries overall, not something")
        print("  specific to these genes. Do not describe them as 'highly conserved' on the")
        print("  strength of this analysis.")

    inv = out["background_invariant_pct"].max()
    if inv >= 40:
        print(f"\n  CONTEXT: up to {inv:.0f}% of core genes in some clade have no segregating")
        print("  sites at all. In that background, carrying 1-2 sites is ordinary, not")
        print("  remarkable — which is exactly why this test was needed rather than an eye.")


def make_figure(out, bg, path, dpi):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n  matplotlib unavailable — table written, figure skipped.")
        return

    clades = [c for c in CLADES if (out.clade == c).any()]
    fig, axes = plt.subplots(1, len(clades), figsize=(3.7 * len(clades), 3.5), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, c in zip(axes, clades):
        b = bg[(bg.clade == c) & bg["density"].notna()]["density"].to_numpy()
        # Cumulative curve: for each diversity level, the share of core genes at or below it.
        # A step at zero is expected and is the invariant fraction, which the reader must see.
        xs = np.sort(b)
        ax.plot(xs, np.arange(1, xs.size + 1) / xs.size * 100, color="#999999", lw=1.4)
        ax.set_xscale("symlog", linthresh=1e-4)
        sub = out[out.clade == c]
        for _, r in sub.iterrows():
            cand = r["is_candidate"]
            ax.scatter([r["density"]], [r["percentile_conservation"]],
                       s=50 if cand else 22, c="#1a1a1a" if cand else "none",
                       edgecolors="#1a1a1a" if cand else "#888888", linewidths=1.0, zorder=5)
            if cand:
                ax.annotate(r["label"], (r["density"], r["percentile_conservation"]),
                            xytext=(6, -2), textcoords="offset points", fontsize=7,
                            fontweight="bold", zorder=6)
        ax.axhline(25, color="#cccccc", lw=0.8, ls=":")
        ax.set_title(f"subsp. {c}\n{b.size} core genes, {int((b == 0).sum())} invariant",
                     fontsize=8.5, loc="left")
        ax.set_xlabel("segregating sites per analysable column")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("percentile of core genes\nat or below this diversity")
    fig.suptitle("Conservation of the candidates against the core genome of their own subspecies",
                 fontsize=9.5, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        try:
            fig.savefig(f"{path}.{ext}", dpi=dpi)
            print(f"-> {path}.{ext}")
        except OSError as e:
            print(f"  could not write {path}.{ext} ({e})")
    plt.close(fig)


if __name__ == "__main__":
    main()
