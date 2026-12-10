#!/usr/bin/env python3
"""Place each candidate's Tajima's D against a GENOME-WIDE EMPIRICAL NULL, within each clade.

THE PROBLEM THIS SOLVES
-----------------------
Tajima's D has an analytical null distribution, but it is the null for a single panmictic
population of constant size with no recombination and random sampling. X. fastidiosa violates
every one of those:

  * deep subdivision into subspecies (handled by computing within clades, script 04);
  * strong demographic history inside each subspecies — introduction and clonal expansion in both
    North and South America — which shifts D on its own;
  * extensive homologous recombination, including between subspecies (this pipeline runs
    ClonalFrameML precisely because of it), which breaks the independence the null assumes;
  * a convenience sample: genomes were sequenced because they came from outbreaks across many
    hosts, countries and continents, not drawn at random. Tajima's D has no correction for
    ascertainment of that kind.

So comparing an observed D to its textbook expectation of 0 is meaningless here, and comparing it
to 13 housekeeping genes is honest but hopelessly underpowered — that comparison gave p = 0.43 in
the pooled analysis and will not improve with 5 genes against 8.

THE FIX
-------
Build the null from the data instead of from theory. Compute D for every core gene in the same
clade, with the same cleaning and the same statistic, and ask where the candidate falls in that
distribution. Every confounder above is shared by all genes in that clade, so it is absorbed into
the null rather than left to bias the test. The resulting percentile is interpretable: "this gene
sits at the 97th percentile of core-genome diversity in subsp. multiplex" is a defensible claim,
where "D = +1.4, therefore balancing selection" is not.

This is a test of OUTLIER STATUS, not of selection. A gene in the tail of the empirical
distribution is unusual relative to the rest of the genome; selection is one explanation among
several (variable recombination rate, gene conversion, annotation or alignment artefacts, mapping
of paralogues). The output says outlier, and the write-up should too.

CROSS-SOURCE CALIBRATION
------------------------
The candidates' alignments come from the earlier `snp_analysis` archive; the null comes from this
pipeline's Roary run. Two different alignment procedures, so a difference in D could in principle
come from the alignment rather than the biology. That is checkable, not just confessable: the
reference genes exist in BOTH sources and are matched by name to their Roary cluster, so D is
computed twice for them and the agreement is reported. If the two sources agree on the reference
genes, cross-source placement of the candidates is calibrated; if they do not, the script says so
and the percentiles should not be used.

Run on: the cluster, from the project root.
    micromamba activate xf_snake
    python scripts/table_selection_pressure/05_tajimas_d_genomewide_null.py \
        --roary-aln-dir roary_out/pan_genome_sequences \
        --target-aln-dir data/table_selection_pressure/snp_analysis/snp_analysis
Add --selftest to verify the vectorised site counter against the validated one first.
"""
import argparse
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tajima_core import (  # noqa: E402
    MIN_N, XYPS, load_alignment, load_subspecies, norm_gene, report_resolution, resolve_ids,
    segregating_fast, selftest_segregating, tajima_textbook, trim_and_filter,
)

CLADES = ["fastidiosa", "multiplex", "pauca", "morus", "sandyi"]  # five subspecies, see data/strain_subspecies_final.tsv

# Set once per worker process; alignment files are read independently so this is safe.
_CTX = {}


def _init(acc_list, acc2sub, strain2acc, max_col_gap, max_gap_frac, min_frac, sizes):
    _CTX.update(acc_list=acc_list, acc2sub=acc2sub, strain2acc=strain2acc,
                max_col_gap=max_col_gap, max_gap_frac=max_gap_frac,
                min_frac=min_frac, sizes=sizes)


def d_per_clade(path):
    """D for one alignment in each clade. Returns {clade: (D, S, n)} plus the gene name.

    Genes are required to be present in at least --min-frac of the clade's genomes. Without that
    the null would mix core genes with accessory genes carried by a handful of strains, and an
    accessory gene's D is estimated from a different, smaller sample — it does not belong in a
    null that a core-gene candidate is being compared against.
    """
    try:
        mat0, ids0 = load_alignment(path)
    except Exception as e:
        return Path(path).name, {}, f"{type(e).__name__}: {e}"
    id_to_acc, _ = resolve_ids(ids0, _CTX["acc_list"], _CTX["strain2acc"])

    out = {}
    for c in CLADES:
        idx = [i for i, s in enumerate(ids0)
               if (a := id_to_acc.get(s)) and _CTX["acc2sub"].get(a) == c]
        n_genomes = len({id_to_acc[ids0[i]] for i in idx}) if idx else 0
        if n_genomes < max(MIN_N, _CTX["min_frac"] * _CTX["sizes"][c]):
            continue
        mat, ids, _, _ = trim_and_filter(mat0[sorted(idx), :], [ids0[i] for i in sorted(idx)],
                                         _CTX["max_col_gap"], _CTX["max_gap_frac"])
        if mat.shape[0] < MIN_N or mat.shape[1] == 0:
            continue
        _, counts, clean = segregating_fast(mat)
        D, _, _, S = tajima_textbook(mat.shape[0], counts)
        # Every gene passing clade coverage is returned, D finite or not. Genes with no
        # segregating sites have no D, but they are precisely the ones the CONSERVATION
        # comparison needs: dropping them here would build a background of variable genes only,
        # against which a near-invariant candidate could never be placed.
        out[c] = (float(D), int(S), int(mat.shape[0]), int(clean))
    return Path(path).name, out, None


def empirical_p(value, null):
    """Two-tailed empirical p and percentile for `value` against the array `null`.

    The (k+1)/(m+1) form is used so p can never be reported as exactly 0: with m genes in the null
    the resolution is bounded by 1/(m+1), and claiming a smaller p than the null can resolve would
    be an overstatement.
    """
    null = np.asarray([v for v in null if np.isfinite(v)])
    if null.size == 0 or not np.isfinite(value):
        return np.nan, np.nan, 0
    pct = float((null < value).mean() * 100)
    centre = float(np.median(null))
    k = int((np.abs(null - centre) >= abs(value - centre)).sum())
    return (k + 1) / (null.size + 1), pct, null.size


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--roary-aln-dir", default="roary_out/pan_genome_sequences",
                   help="Roary per-cluster alignments — the source of the null")
    p.add_argument("--target-aln-dir", required=True,
                   help="Per-gene alignments for the candidates and reference genes")
    p.add_argument("--subspecies", default="data/strain_subspecies_final.tsv")
    p.add_argument("--out-prefix", default="qc/table_selection_pressure/tajimas_d_null")
    p.add_argument("--max-col-gap", type=float, default=0.20)
    p.add_argument("--max-gap-frac", type=float, default=0.10)
    p.add_argument("--min-frac", type=float, default=0.90,
                   help="A gene must be present in this fraction of a clade's genomes to enter "
                        "the null [default 0.90, i.e. core within the clade]")
    p.add_argument("--min-null", type=int, default=100,
                   help="Refuse to report percentiles if the null has fewer genes than this")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--limit", type=int, default=0, help="Scan only N alignments (for testing)")
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()

    if a.selftest:
        n = selftest_segregating(trials=200)
        print(f"selftest: vectorised site counter matches the validated one on {n} random "
              f"alignments.\n")

    sub = load_subspecies(a.subspecies)
    acc_list = sub["accession"].astype(str).tolist()
    acc2sub = dict(zip(sub["accession"].astype(str), sub["subspecies"].astype(str)))
    strain2acc = dict(zip(sub["strain"].astype(str), sub["accession"].astype(str)))
    sizes = {c: int((sub.subspecies == c).sum()) for c in CLADES}
    print("Clade sizes: " + ", ".join(f"{c} {sizes[c]}" for c in CLADES))
    print(f"A gene enters the null if present in >= {a.min_frac:.0%} of a clade's genomes "
          + "(" + ", ".join(f"{c} >= {max(MIN_N, int(a.min_frac * sizes[c]))}" for c in CLADES)
          + ")\n")

    # ---------------------------------------------------------------- the null
    rdir = Path(a.roary_aln_dir)
    nulls_files = sorted(list(rdir.glob("*.fa.aln")) + list(rdir.glob("*.fa")))
    if not nulls_files:
        sys.exit(f"No alignments in {rdir}. Roary writes pan_genome_sequences/ only with -e; "
                 f"check the roary rule ran to completion.")
    if a.limit:
        nulls_files = nulls_files[:a.limit]
    print(f"--- building the null from {len(nulls_files)} Roary cluster alignments ---")

    _, probe = load_alignment(nulls_files[0])
    _, diag = resolve_ids(probe, acc_list, strain2acc)
    if not report_resolution(diag):
        sys.exit("\nAborting: Roary alignment headers cannot be tied to genomes.")

    null_rows, cons_rows, failures = [], [], []
    with ProcessPoolExecutor(a.threads, initializer=_init,
                             initargs=(acc_list, acc2sub, strain2acc, a.max_col_gap,
                                       a.max_gap_frac, a.min_frac, sizes)) as ex:
        for k, (name, res, err) in enumerate(ex.map(d_per_clade, map(str, nulls_files),
                                                    chunksize=32), 1):
            if err:
                failures.append((name, err))
            for c, (D, S, n, clean) in res.items():
                row = dict(gene=norm_gene(name), clade=c, tajimas_D=D,
                           segregating_sites=S, n=n, columns_analysable=clean)
                # Two backgrounds from one scan, deliberately kept apart:
                #   _distribution.tsv  genes with a defined D  -> the Tajima's D null
                #   _conservation.tsv  EVERY gene, S included  -> the conservation null
                # Mixing them would be wrong in both directions: a D null containing NaNs, and a
                # conservation null missing every invariant gene.
                cons_rows.append(row)
                if np.isfinite(D):
                    null_rows.append(row)
            if k % 500 == 0:
                print(f"    {k}/{len(nulls_files)} scanned")

    null = pd.DataFrame(null_rows)
    if null.empty:
        sys.exit("The null is empty — no Roary cluster met the clade-coverage requirement.")
    null.to_csv(f"{a.out_prefix}_distribution.tsv", sep="\t", index=False)

    cons = pd.DataFrame(cons_rows)
    cons.to_csv(f"{a.out_prefix}_conservation.tsv", sep="\t", index=False)
    inv = int((cons["segregating_sites"] == 0).sum())
    print(f"\n  conservation background: {len(cons)} gene x clade values, of which {inv} "
          f"({inv / max(len(cons), 1):.0%}) have no\n  segregating sites at all — these are "
          f"absent from the D null by construction and are what\n  script 08 needs.")

    print(f"\n  null built: {len(null)} gene x clade values from "
          f"{null.gene.nunique()} genes")
    if failures:
        print(f"  {len(failures)} alignment(s) could not be read; first: {failures[0]}")
    usable = {}
    for c in CLADES:
        v = null[null.clade == c]["tajimas_D"]
        usable[c] = len(v)
        if len(v):
            print(f"  {c:<11s}: n={len(v):5d}  median {v.median():+.3f}  "
                  f"2.5th {v.quantile(.025):+.3f}  97.5th {v.quantile(.975):+.3f}")
    thin = [c for c in CLADES if usable.get(c, 0) < a.min_null]
    if thin:
        print(f"\n  WARNING: the null for {', '.join(thin)} has fewer than {a.min_null} genes. "
              f"Percentiles\n  there are too coarse to quote; treat them as indicative only.")

    print("\n  NOTE: the median of each null is not 0. That displacement IS the demography,")
    print("  recombination and sampling of this dataset, measured rather than assumed. It is the")
    print("  reason the textbook null does not apply and this one does.")

    # ---------------------------------------------------------------- the targets
    tdir = Path(a.target_aln_dir)
    tfiles = sorted(f for f in tdir.glob("*.fa.aln") if "codon" not in f.name)
    if not tfiles:
        sys.exit(f"No *.fa.aln in {tdir}")
    print(f"\n--- placing {len(tfiles)} target genes against the null ---")

    _init(acc_list, acc2sub, strain2acc, a.max_col_gap, a.max_gap_frac, 0.0, sizes)
    rows = []
    for f in tfiles:
        gene = norm_gene(f.name)
        label = XYPS.get(gene, gene)
        _, res, err = d_per_clade(str(f))
        for c in CLADES:
            if c not in res:
                rows.append(dict(gene=gene, label=label, clade=c, tajimas_D=np.nan,
                                 note="too few sequences in this clade"))
                continue
            D, S, n, clean = res[c]
            if not np.isfinite(D):
                # d_per_clade now returns clades with no defined D as well, so that script 05's
                # conservation output can see invariant genes. Placing one against the D null
                # would be meaningless, so it is recorded as unplaceable rather than dropped.
                rows.append(dict(gene=gene, label=label, clade=c, is_candidate=gene in XYPS,
                                 tajimas_D=np.nan, segregating_sites=S, n=n,
                                 note=f"S = {S}: no Tajima's D is defined in this clade"))
                continue
            # A gene must not contribute to the null it is tested against.
            nl = null[(null.clade == c) & (null.gene != gene)]["tajimas_D"].to_numpy()
            pv, pct, m = empirical_p(D, nl)
            rows.append(dict(gene=gene, label=label, clade=c, is_candidate=gene in XYPS,
                             tajimas_D=round(D, 4), segregating_sites=S, n=n,
                             percentile=round(pct, 1) if np.isfinite(pct) else np.nan,
                             empirical_p=round(pv, 4) if np.isfinite(pv) else np.nan,
                             null_size=m))

    tgt = pd.DataFrame(rows)
    calibrate(tgt, null, tdir, a)

    # Multiple testing across genes x clades, within clade.
    tgt["p_bh"] = np.nan
    for c in CLADES:
        m = (tgt.clade == c) & tgt["empirical_p"].notna()
        if m.sum():
            tgt.loc[m, "p_bh"] = benjamini_hochberg(tgt.loc[m, "empirical_p"].to_numpy())
    tgt.to_csv(f"{a.out_prefix}_targets.tsv", sep="\t", index=False)

    print("\n--- where each gene sits in its clade's core-genome distribution ---")
    show = tgt[tgt["percentile"].notna()].copy()
    if show.empty:
        print("  Nothing placeable.")
    else:
        piv = show.pivot_table(index="label", columns="clade", values="percentile")
        piv["candidate"] = [lab in XYPS.values() for lab in piv.index]
        print("  (values are percentiles of the core-genome D distribution in that clade)")
        print(piv.round(1).sort_values("candidate", ascending=False).to_string())

        sig = show[show["p_bh"] < 0.05] if "p_bh" in show else show.iloc[:0]
        print(f"\n  {len(sig)} gene x clade cell(s) are outliers after Benjamini-Hochberg "
              f"(q < 0.05).")
        if len(sig):
            for _, r in sig.sort_values("empirical_p").iterrows():
                tag = "CANDIDATE" if r.get("is_candidate") else "reference"
                print(f"    {r.label:<10s} {r.clade:<11s} D={r.tajimas_D:+.3f} "
                      f"pct={r.percentile:5.1f}  q={r.p_bh:.4f}  [{tag}]")
        cand = show[show.get("is_candidate", False) == True]  # noqa: E712
        if len(cand):
            n_out = int((cand["p_bh"] < 0.05).sum()) if "p_bh" in cand else 0
            print(f"\n  Of {len(cand)} candidate x clade cells, {n_out} are outliers.")
            if n_out == 0:
                print("  The candidates are not distinguishable from the core genome of their own")
                print("  clade. That is a clean negative result and the correct thing to report:")
                print("  their diversity gives no evidence of unusual selective history. It does")
                print("  not argue against them as effectors — the other evidence lines in this")
                print("  paper are what support that — it only means this axis is uninformative,")
                print("  and the prioritisation score should not lean on it.")

    print(f"\n-> {a.out_prefix}_distribution.tsv\n-> {a.out_prefix}_targets.tsv")


def benjamini_hochberg(p):
    """BH-adjusted q-values, order preserved."""
    p = np.asarray(p, dtype=float)
    m = p.size
    order = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = m - rank
        prev = min(prev, p[i] * m / k)
        q[i] = prev
    return q


def calibrate(tgt, null, tdir, a):
    """Check that D from the target alignments agrees with D from the Roary alignments.

    Only the reference genes can be checked: their Roary cluster is found by name. The candidates
    are hypothetical proteins and carry no gene name to match on, which is exactly why they are
    taken from the target directory in the first place. So this is a calibration on the genes that
    permit it, extrapolated to the ones that do not — a real limitation, stated rather than hidden.
    """
    print("\n--- cross-source calibration (reference genes present in both sources) ---")
    ref = tgt[(tgt.get("is_candidate", False) == False) & tgt["tajimas_D"].notna()]  # noqa: E712
    if ref.empty:
        print("  No reference genes placed — calibration not possible.")
        return
    merged = ref.merge(null, on=["gene", "clade"], suffixes=("_target", "_roary"))
    if merged.empty:
        print("  No reference gene name matched a Roary cluster name, so the two sources cannot")
        print("  be compared directly. Roary names clusters from the Prokka annotation, so a")
        print("  mismatch usually means the annotation used a different symbol (e.g. 'gyrA_1').")
        print("  Without this check, the candidate percentiles rest on an UNVERIFIED assumption")
        print("  that the two alignment procedures give the same D. Say so if you report them.")
        return
    diff = (merged["tajimas_D_target"] - merged["tajimas_D_roary"]).abs()
    print(f"  {len(merged)} reference gene x clade pair(s) matched by name.")
    print(f"  |D(target) - D(Roary)|: median {diff.median():.3f}, max {diff.max():.3f}")
    for _, r in merged.sort_values("tajimas_D_target").iterrows():
        print(f"    {r.label:<10s} {r.clade:<11s} target {r.tajimas_D_target:+.3f} vs "
              f"Roary {r.tajimas_D_roary:+.3f}")
    spread = null.groupby("clade")["tajimas_D"].std().mean()
    print(f"  for scale, the null's own standard deviation averages {spread:.3f}")
    if diff.median() > 0.5 * spread:
        print("  CALIBRATION POOR: the gap between sources is a sizeable fraction of the null's")
        print("  spread, so a candidate's percentile may reflect the alignment procedure rather")
        print("  than its diversity. Rebuild the candidate alignments from the Roary clusters")
        print("  before quoting percentiles.")
    else:
        print("  Calibration acceptable: the two sources agree to well within the null's spread,")
        print("  so placing the candidates against the Roary null is sound.")


if __name__ == "__main__":
    main()
