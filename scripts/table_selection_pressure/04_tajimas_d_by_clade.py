#!/usr/bin/env python3
"""Tajima's D recomputed WITHIN each subspecies clade, instead of across all 103 genomes pooled.

WHY
---
The pooled analysis (01_fix_tajimas_d.py) gave positive D for 17 of 18 genes, candidates and
housekeeping genes alike, with the candidates falling entirely inside the housekeeping range
(Mann-Whitney p = 0.43). That is the expected signature of population subdivision, not of
selection: X. fastidiosa is split into deeply divergent subspecies, and pooling divergent lineages
creates an excess of intermediate-frequency variants at *every* locus. Pooled D therefore cannot
distinguish a gene under selection from the structure of the sample.

Computing D separately inside each anchored clade removes that specific confounder.

WHAT THIS BUYS, AND WHAT IT DOES NOT
------------------------------------
It does NOT make the absolute value of D interpretable as "selection". Each subspecies carries its
own demographic history, and those histories are known to be strong: subsp. fastidiosa in North
America and subsp. pauca in South America both reflect introduction and clonal expansion, which
skews D negative independently of selection. On top of that the sample is a convenience sample —
genomes were sequenced because they came from disease outbreaks across different hosts, countries
and continents, not drawn at random from the population — and Tajima's D has no correction for
ascertainment of that kind. Recombination, which is extensive in this species (it is why
ClonalFrameML is in this pipeline at all), further breaks the independence the null assumes.

What it DOES buy is the comparison that matters: within one clade, every gene shares the same
demographic history, the same sampling scheme and the same recombination regime. So a candidate
gene that departs from the housekeeping genes *within that clade* is departing from a background
that already absorbs all four confounders. That is a relative statement, and a relative statement
is the only kind this dataset supports. Script 05 gives it power by replacing the 13 housekeeping
genes with a genome-wide empirical null.

A second thing becomes visible here that the pooled analysis hides: whether a gene behaves the
same way in all three subspecies. Concordance across clades is reassuring; a gene that departs in
one clade only is a more specific and more interesting observation than any pooled number.

SAMPLE SIZES are small (fastidiosa 19, multiplex 29, pauca 23 of the 103; the remaining 32 fall
outside the three anchored clades and are excluded rather than forced into a label). D is defined
for n >= 4, so these work, but with wide variance and many genes dropping to S = 0 within a clade.
`segregating_sites` is reported per clade for exactly that reason: a gene with S = 0 in a clade is
uninformative there, which is not the same as having D = 0.

PARALOGUES: 8 of the 18 alignments hold more sequences than genomes. Per the decision taken, they
are reported with a caveat rather than dropped. To make that caveat a measured quantity rather
than a hand-wave, D is also computed on a one-copy-per-genome subset, so the columns show how much
the duplication actually moves the number.

Run on: the cluster, from the project root.
    micromamba activate xf_snake
    python scripts/table_selection_pressure/04_tajimas_d_by_clade.py \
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
from _tajima_core import (  # noqa: E402
    MIN_N, XYPS, load_alignment, load_subspecies, norm_gene, report_resolution, resolve_ids,
    tajima_from_alignment,
)

CLADES = ["fastidiosa", "multiplex", "pauca", "morus", "sandyi"]  # five subspecies, see data/strain_subspecies_final.tsv


def subset_rows(mat0, ids0, wanted_idx):
    """Return the alignment restricted to the given row indices."""
    idx = sorted(wanted_idx)
    return mat0[idx, :], [ids0[i] for i in idx]


def first_copy_per_genome(ids, id_to_acc, rows):
    """One row per genome: keep the first sequence seen for each accession.

    Used only for the paralogue sensitivity column. "First" is arbitrary — that is the point.
    If which copy is kept changed the answer materially, the caveat would need to become a
    decision instead; the output columns are what show whether it does.
    """
    seen, keep = set(), []
    for i in rows:
        acc = id_to_acc.get(ids[i])
        if acc and acc not in seen:
            seen.add(acc)
            keep.append(i)
    return keep


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--aln-dir", required=True)
    p.add_argument("--subspecies", default="data/strain_subspecies_final.tsv")
    p.add_argument("--out", default="qc/table_selection_pressure/tajimas_d_by_clade.tsv")
    p.add_argument("--max-col-gap", type=float, default=0.20)
    p.add_argument("--max-gap-frac", type=float, default=0.10)
    p.add_argument("--min-sites", type=int, default=3,
                   help="Below this many segregating sites in a clade, D is reported but marked "
                        "uninformative [default 3]")
    a = p.parse_args()

    sub = load_subspecies(a.subspecies)
    acc_list = sub["accession"].astype(str).tolist()
    acc2sub = dict(zip(sub["accession"].astype(str), sub["subspecies"].astype(str)))
    strain2acc = dict(zip(sub["strain"].astype(str), sub["accession"].astype(str)))
    sizes = {c: int((sub.subspecies == c).sum()) for c in CLADES}
    print("Clade sizes from " + a.subspecies + ": "
          + ", ".join(f"{c} {sizes[c]}" for c in CLADES)
          + f", unassigned {int((sub.subspecies == 'unassigned').sum())} (excluded)\n")

    files = sorted(f for f in Path(a.aln_dir).glob("*.fa.aln") if "codon" not in f.name)
    if not files:
        sys.exit(f"No *.fa.aln found in {a.aln_dir}")
    print(f"{len(files)} alignments\n")

    # Resolve the id convention once, on the first alignment, and reuse it. Doing it per file
    # would let a convention change mid-directory pass unnoticed, so the rate is re-checked below.
    _, probe_ids = load_alignment(files[0])
    print(f"--- id mapping (probed on {files[0].name}) ---")
    _, diag = resolve_ids(probe_ids, acc_list, strain2acc)
    if not report_resolution(diag):
        sys.exit("\nAborting: sequences cannot be tied to genomes, so per-clade D would be "
                 "assigning\nsequences to subspecies arbitrarily. See the example ids above.")
    print()

    rows, low_map = [], []
    for f in files:
        gene = norm_gene(f.name)
        label = XYPS.get(gene, gene)
        mat0, ids0 = load_alignment(f)
        id_to_acc, d = resolve_ids(ids0, acc_list, strain2acc)
        if d["matched"] / max(d["total"], 1) < 0.90:
            low_map.append((label, d["matched"], d["total"]))

        # Which rows belong to which clade
        by_clade = {c: [] for c in CLADES}
        for i, sid in enumerate(ids0):
            acc = id_to_acc.get(sid)
            s = acc2sub.get(acc) if acc else None
            if s in by_clade:
                by_clade[s].append(i)

        line = [f"  {label:<10s}"]
        for c in CLADES:
            idx = by_clade[c]
            n_genomes = len({id_to_acc[ids0[i]] for i in idx}) if idx else 0
            dup = len(idx) - n_genomes          # extra copies = paralogues inside this clade

            rec = dict(gene=gene, label=label, clade=c, n_sequences_in_clade=len(idx),
                       n_genomes_in_clade=n_genomes, extra_paralogue_copies=dup,
                       clade_size_expected=sizes[c])

            if len(idx) < MIN_N:
                rec.update(tajimas_D=np.nan, segregating_sites=0, informative=False,
                           note=f"n={len(idx)} below the minimum of {MIN_N}")
                rows.append(rec)
                line.append(f"{c[:4]}: n/a    ")
                continue

            res = tajima_from_alignment(*subset_rows(mat0, ids0, idx),
                                        a.max_col_gap, a.max_gap_frac)
            rec.update(n_analysed=res["n"], alignment_length=res["length"],
                       columns_analysable=res["columns_analysable"],
                       segregating_sites=res["segregating_sites"],
                       theta_pi=round(res["theta_pi"], 4),
                       theta_watterson=round(res["theta_watterson"], 4),
                       tajimas_D=round(res["tajimas_D"], 4)
                       if np.isfinite(res["tajimas_D"]) else np.nan)

            # Paralogue sensitivity: same clade, one copy per genome.
            if dup > 0:
                sres = tajima_from_alignment(
                    *subset_rows(mat0, ids0, first_copy_per_genome(ids0, id_to_acc, idx)),
                    a.max_col_gap, a.max_gap_frac)
                rec["tajimas_D_one_copy"] = (round(sres["tajimas_D"], 4)
                                             if np.isfinite(sres["tajimas_D"]) else np.nan)
                rec["D_shift_from_paralogues"] = (
                    round(rec["tajimas_D"] - rec["tajimas_D_one_copy"], 4)
                    if np.isfinite(rec["tajimas_D"]) and np.isfinite(rec["tajimas_D_one_copy"])
                    else np.nan)

            rec["informative"] = bool(res["segregating_sites"] >= a.min_sites
                                      and np.isfinite(res["tajimas_D"]))
            rec["note"] = ("" if rec["informative"]
                           else f"S={res['segregating_sites']} — too little variation in this "
                                f"clade to say anything")
            rows.append(rec)
            dstr = (f"{rec['tajimas_D']:+.2f}" if np.isfinite(rec["tajimas_D"] or np.nan)
                    else "  n/a")
            line.append(f"{c[:4]}: {dstr} (S={res['segregating_sites']:3d})"
                        + ("*" if dup else " "))
        print(" ".join(line))

    df = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, sep="\t", index=False)

    if low_map:
        print(f"\n--- {len(low_map)} alignment(s) mapped under 90% of sequences to genomes ---")
        for lab, m, t in low_map:
            print(f"  {lab}: {m}/{t}")
        print("  Their per-clade n is an undercount; treat those rows with caution.")

    print("\n--- how much of the table is actually informative ---")
    tot = len(df)
    inf = int(df["informative"].sum())
    print(f"  {inf}/{tot} gene x clade cells have enough variation (S >= {a.min_sites}).")
    for c in CLADES:
        s = df[df.clade == c]
        print(f"  {c:<11s}: {int(s['informative'].sum())}/{len(s)} informative, "
              f"median S = {s['segregating_sites'].median():.0f}")
    print("  Splitting 103 genomes into clades of ~20 costs variation; that is the price of")
    print("  removing the subdivision confounder, and it is why script 05 builds a null from")
    print("  every core gene rather than relying on these 18.")

    if "D_shift_from_paralogues" in df:
        sh = df["D_shift_from_paralogues"].dropna()
        if len(sh):
            print("\n--- paralogue caveat, measured ---")
            print(f"  {len(sh)} cell(s) contain extra copies. |shift in D| when reduced to one "
                  f"copy per genome: median {sh.abs().median():.3f}, max {sh.abs().max():.3f}")
            worst = df.loc[df["D_shift_from_paralogues"].abs().idxmax()]
            print(f"  largest: {worst.label} / {worst.clade}  "
                  f"{worst.tajimas_D:+.3f} -> {worst.tajimas_D_one_copy:+.3f}")
            print("  Reported with a caveat per the decision taken. These numbers are what the")
            print("  caveat should quote, so a reader can judge it instead of trusting it.")

    compare_within_clade(df, a.min_sites)
    print(f"\n-> {a.out}")


def compare_within_clade(df, min_sites):
    """Candidates vs housekeeping genes, inside each clade.

    Repeated per clade because this is the comparison the per-clade analysis was done to make.
    It is still only ~5 vs ~8 genes, so it is badly underpowered — the verdict printed here is
    mostly a check that nothing dramatic is being missed, not the real test. Script 05 is.
    """
    try:
        from scipy.stats import mannwhitneyu
    except ImportError:
        mannwhitneyu = None

    print("\n--- candidates vs housekeeping, within each clade ---")
    for c in CLADES:
        s = df[(df.clade == c) & df.informative]
        x = s[s.gene.isin(XYPS)]["tajimas_D"].dropna().to_numpy()
        r = s[~s.gene.isin(XYPS) & (s.extra_paralogue_copies == 0)]["tajimas_D"].dropna().to_numpy()
        if len(x) < 2 or len(r) < 2:
            print(f"  {c:<11s}: too few informative genes to compare "
                  f"({len(x)} candidates, {len(r)} housekeeping)")
            continue
        pval = mannwhitneyu(x, r)[1] if mannwhitneyu is not None else np.nan
        inside = x.min() >= r.min() and x.max() <= r.max()
        print(f"  {c:<11s}: candidates {x.min():+.2f}..{x.max():+.2f} (n={len(x)}) vs "
              f"housekeeping {r.min():+.2f}..{r.max():+.2f} (n={len(r)})"
              + (f"  p={pval:.3f}" if np.isfinite(pval) else "")
              + ("  [candidates inside background]" if inside else "  [candidates extend beyond]"))

    print("\n--- same gene across the three clades ---")
    piv = (df[df.informative].pivot_table(index="label", columns="clade", values="tajimas_D"))
    if piv.empty:
        print("  Nothing informative in enough clades to compare.")
        return
    piv["range"] = piv.max(axis=1) - piv.min(axis=1)
    piv["sign_flips"] = piv[[c for c in CLADES if c in piv]].apply(
        lambda row: row.dropna().gt(0).nunique() > 1, axis=1)
    print(piv.sort_values("range", ascending=False).round(2).to_string())
    flips = piv[piv["sign_flips"]]
    if len(flips):
        print(f"\n  {len(flips)} gene(s) change the SIGN of D between clades: "
              f"{', '.join(flips.index)}")
        print("  A sign change means the pooled value was averaging opposite behaviours, so the")
        print("  pooled number for those genes should not be quoted on its own.")
    else:
        print("\n  No gene changes the sign of D between clades — the clades agree in direction.")


if __name__ == "__main__":
    main()
