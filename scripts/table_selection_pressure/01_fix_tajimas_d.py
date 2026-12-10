#!/usr/bin/env python3
"""Recompute Tajima's D from the per-gene alignments, correctly and verifiably.

WHY THIS EXISTS
---------------
The values in the master spreadsheet are wrong in two independent ways:

1. The formula recorded in the old draft is literally incomplete — "D = (theta_T - theta_W) /"
   with no denominator. Without normalising by the standard deviation of that difference the
   result is not Tajima's D, it is the raw gap between two diversity estimators: it has no known
   null distribution, so it cannot be tested and cannot be compared between genes of different
   length or sample size.

2. The spreadsheet values are inflated by exactly 10,000x (8.1737 in the raw CSV became 81737),
   the signature of a decimal-separator change on an Excel export.

TWO IMPLEMENTATIONS, CROSS-CHECKED
----------------------------------
Given that history, one implementation is not enough. This script computes D twice —
once from the textbook formula written out in full here, once with scikit-allel — and fails if
they disagree beyond floating-point tolerance. Agreement between two independent routes is the
check that the missing denominator is genuinely present and correct.

The formula itself is written out in full in `_tajima_core.py`, which this script imports. Keeping
it in one place is the point: scripts 04 (per-clade) and 05 (genome-wide null) import the same
code, so the cross-check run here covers them too.

WHAT THIS SCRIPT CANNOT TELL YOU
--------------------------------
D is computed here across all 103 genomes pooled. X. fastidiosa is deeply subdivided into
subspecies, and a subdivided sample inflates D at *every* locus — so the pooled values cannot
separate selection on a gene from the structure of the sample. The `interpret()` block at the end
makes that explicit and tests it against the reference genes. Scripts 04 and 05 are what actually
address it: 04 recomputes D within each subspecies clade, 05 builds a genome-wide empirical null
within each clade so a candidate can be placed as a percentile rather than against a neutral
expectation the data cannot satisfy.

Run on: the cluster, from the project root.
    micromamba activate xf_snake
    python scripts/table_selection_pressure/01_fix_tajimas_d.py \
        --aln-dir data/table_selection_pressure/snp_analysis/snp_analysis
"""
import argparse
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
# The formula, the alignment cleaning and the scikit-allel wrapper live in _tajima_core so that
# the per-clade (04) and genome-wide (05) analyses run the *same* validated code. Transcribing
# the formula a second time is how the missing-denominator bug would come back.
from _tajima_core import (  # noqa: E402
    VALID, XYPS, load_alignment, segregating, tajima_allel, tajima_textbook, trim_and_filter,
)


def interpret(df):
    """Compare the candidates against the reference genes, and say what the comparison licenses.

    This block exists because a corrected number is still easy to over-read. The candidates were
    expected to show a selection signal that the housekeeping genes would not; whether they do is
    decided here rather than by eye, and the answer is printed whichever way it comes out.

    The confounder that dominates this dataset: Tajima's D is positive when intermediate-frequency
    variants are in excess, which balancing selection produces — but so does population
    subdivision, and X. fastidiosa is deeply subdivided into subspecies (see
    scripts/fig1_pangenome/09c_assign_subspecies.py). A structured sample inflates D at EVERY
    locus. So a positive D at a candidate gene is only evidence of selection on that gene if the
    housekeeping genes, which have no reason to be under balancing selection, are not equally
    positive. That is exactly what the reference genes are in this table for; without them the
    candidates' values are uninterpretable.

    Only reference genes free of the paralogue flag are used as the comparison set: where an
    alignment holds more than one copy per genome, D mixes within- and between-paralogue variation
    and is not the same quantity.
    """
    try:
        from scipy.stats import mannwhitneyu
    except ImportError:
        mannwhitneyu = None

    ok = df["tajimas_D"].notna()
    xyp = df[ok & df["gene"].isin(XYPS)]
    ref = df[ok & ~df["gene"].isin(XYPS) & ~df["more_seqs_than_genomes"]]
    flagged = df[ok & ~df["gene"].isin(XYPS) & df["more_seqs_than_genomes"]]

    print("\n--- candidates vs reference genes ---")
    if len(xyp) < 2 or len(ref) < 2:
        print("  Too few genes in one group to compare.")
        return
    x, r = xyp["tajimas_D"].to_numpy(), ref["tajimas_D"].to_numpy()
    print(f"  candidates ({len(x)})          : {x.min():+.2f} to {x.max():+.2f}  "
          f"median {np.median(x):+.2f}")
    print(f"  housekeeping, unflagged ({len(r)}): {r.min():+.2f} to {r.max():+.2f}  "
          f"median {np.median(r):+.2f}")
    if len(flagged):
        print(f"  ({len(flagged)} further reference gene(s) excluded for paralogues)")

    if mannwhitneyu is not None:
        _, pval = mannwhitneyu(x, r)
        print(f"  Mann-Whitney U, two-sided: p = {pval:.3f}")
    else:
        pval = np.nan
        print("  scipy not available — no test run")

    inside = x.min() >= r.min() and x.max() <= r.max()
    n_pos = int((df.loc[ok, "tajimas_D"] > 0).sum())
    print(f"  genes with D > 0: {n_pos}/{int(ok.sum())}")

    print("\n  Reading:")
    if np.isfinite(pval) and pval < 0.05 and not inside:
        print("    The candidates separate from the housekeeping background. A per-gene selection")
        print("    claim is defensible, but still state the subspecies structure as a caveat.")
    else:
        print("    The candidates do NOT separate from the housekeeping background"
              + (" and fall entirely inside its range" if inside else "") + ".")
        print("    Housekeeping genes have no reason to be under balancing selection, so a shared")
        print("    positive D across nearly every locus is the expected signature of the")
        print("    subspecies structure of the sample, not of selection on individual genes.")
        print("    This table therefore cannot support 'the candidates are under balancing")
        print("    selection'. What it supports is the weaker, true statement: the candidates'")
        print("    diversity is unexceptional against the genome-wide background. Reporting the")
        print("    positive values as a selection signal would be an artefact of ignoring the")
        print("    controls that are in this very table.")
        print("    To ask the per-gene question properly, D has to be computed within a single")
        print("    subspecies clade, or compared against a genome-wide null built from the same")
        print("    structured sample rather than against the neutral expectation.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--aln-dir", required=True,
                   help="Directory holding the per-gene *.fa.aln nucleotide alignments")
    p.add_argument("--out", default="qc/table_selection_pressure/tajimas_d_recomputed.tsv")
    p.add_argument("--tol", type=float, default=1e-6,
                   help="Max allowed disagreement between the two implementations")
    p.add_argument("--max-col-gap", type=float, default=0.20,
                   help="Trim columns whose gap fraction exceeds this, BEFORE judging sequences "
                        "[default 0.20]. Removes aligner padding around unusually long sequences.")
    p.add_argument("--max-gap-frac", type=float, default=0.10,
                   help="After trimming, drop sequences still gappier than this [default 0.10]")
    p.add_argument("--n-genomes", type=int, default=103,
                   help="Expected genomes; alignments with more sequences than this contain "
                        "paralogues and are flagged")
    a = p.parse_args()

    d = Path(a.aln_dir)
    files = sorted(f for f in d.glob("*.fa.aln") if "codon" not in f.name)
    if not files:
        sys.exit(f"No *.fa.aln found in {d}")
    print(f"{len(files)} alignments in {d}\n")

    rows, mismatches, allel_failed = [], [], []
    for f in files:
        gene = f.name.replace(".fa.aln", "")
        mat0, ids0 = load_alignment(f)
        n_raw = mat0.shape[0]
        mat, ids, dropped, cols_trimmed = trim_and_filter(
            mat0, ids0, a.max_col_gap, a.max_gap_frac)
        n, L = mat.shape
        keep, counts, clean_cols = segregating(mat)
        paralogues = n_raw > a.n_genomes
        D, pi, tw, S = tajima_textbook(n, counts)
        D2, err = tajima_allel(counts)
        if err:
            allel_failed.append((gene, err))
        elif np.isfinite(D) and np.isfinite(D2) and abs(D - D2) > a.tol:
            mismatches.append((gene, D, D2))
        rows.append(dict(gene=gene, label=XYPS.get(gene, gene), n_sequences=n,
                         n_sequences_raw=n_raw, sequences_dropped_gappy=dropped,
                         more_seqs_than_genomes=paralogues,
                         alignment_length_raw=mat0.shape[1], columns_trimmed=cols_trimmed,
                         alignment_length=L, columns_analysable=clean_cols, segregating_sites=S,
                         theta_pi=round(pi, 4), theta_watterson=round(tw, 4),
                         pi_per_site=round(pi / L, 6) if L else np.nan,
                         tajimas_D=round(D, 4) if np.isfinite(D) else np.nan,
                         tajimas_D_allel=round(D2, 4) if np.isfinite(D2) else np.nan))
        flag = "  <- PARALOGUES" if paralogues else ""
        print(f"  {XYPS.get(gene, gene):<10s} n={n:3d}/{n_raw:<3d} "
              f"L={L:5d}/{mat0.shape[1]:<5d} cols={clean_cols:5d} S={S:4d} D={D:7.4f}"
              + (f" (allel {D2:7.4f})" if np.isfinite(D2) else " (allel n/a)") + flag)

    df = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, sep="\t", index=False)

    par = df[df["more_seqs_than_genomes"]]
    if len(par):
        print(f"\n--- {len(par)} alignment(s) contain MORE sequences than genomes ---")
        print("Tajima's D assumes one copy of the locus per individual. Where an alignment holds "
              "paralogues,\nthe statistic mixes within- and between-paralogue variation and is "
              "not interpretable as written.")
        print("  " + ", ".join(f"{r.label} ({r.n_sequences_raw} seqs)" for _, r in par.iterrows()))

    thin = df[(df["columns_analysable"] < 0.5 * df["alignment_length_raw"])]
    if len(thin):
        print(f"\n--- {len(thin)} alignment(s) lost over half their columns to gaps ---")
        for _, r in thin.iterrows():
            print(f"  {r.label}: {r.columns_analysable}/{r.alignment_length_raw} columns usable "
                  f"({r.columns_trimmed} trimmed as gap-dominated)")
        print("  A low count here, not an absence of variation, is what produces S = 0.")

    print("\n--- cross-check ---")
    if allel_failed:
        print(f"scikit-allel did not run for {len(allel_failed)} gene(s):")
        for g, e in allel_failed[:3]:
            print(f"    {g}: {e}")
        print("  The textbook values stand alone — treat them as unverified until this is fixed.")
    if mismatches:
        print(f"DISAGREEMENT on {len(mismatches)} gene(s) beyond {a.tol}:")
        for g, x, y in mismatches[:5]:
            print(f"    {g}: textbook {x:.6f} vs allel {y:.6f}")
        sys.exit("Two independent implementations disagree — do not use these numbers.")
    if not allel_failed:
        print(f"Both implementations agree on all {len(df)} genes (tolerance {a.tol}).")

    interpret(df)

    print("\n--- sanity on the magnitude ---")
    finite = df["tajimas_D"].dropna()
    if len(finite):
        print(f"D ranges {finite.min():.3f} to {finite.max():.3f}. Tajima's D is a normalised "
              f"statistic and almost always falls within about -3 to +3;")
        print("  values in the thousands indicate the old 10,000x export error, not biology.")
        if finite.abs().max() > 10:
            print("  WARNING: a value outside the plausible range survived — investigate before use.")
    print(f"\n-> {a.out}")


if __name__ == "__main__":
    main()
