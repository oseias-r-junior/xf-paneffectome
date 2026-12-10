#!/usr/bin/env python3
"""Figure 2B (secretome panel) — relative protein abundance across Temecula1, 9a5c and Fb7.

Reproduces, as code, the TPM-like quantity used in the original figure: Scaffold Score is a
spectral-count-derived score, so dividing each protein's score by the strain's total and scaling
gives a within-strain relative abundance comparable across strains — the same logic as TPM for
RNA-seq.

    abundance_per_10k = 10000 * score_i / sum(scores in that strain)

THE NORMALISATION CHOICE MATTERS, so it is explicit rather than buried:

  --scope all        denominator = every protein detected in that strain.
                     Each strain's own secretome is the reference. A protein can look more
                     abundant in one strain simply because that strain detected fewer proteins
                     overall, which is a property of the experiment, not of the protein.

  --scope shared     denominator = only proteins detected in ALL THREE strains (default).
                     This is the filter you suspected you had applied. It removes the
                     composition effect above, so a difference between strains reflects that
                     protein's share of a comparable denominator. It is the fairer comparison and
                     the one to report; the cost is that proteins absent from one strain drop out
                     of the denominator entirely.

Both are written out so the figure legend can state which was used, and so the effect of the
choice is inspectable rather than assumed.

Caveat worth one line in the Methods: spectral counting is semi-quantitative. Scaffold Score is
not a molar concentration, and ratios between very low-scoring proteins are noisy. Treat the
heatmap as showing relative prominence, not absolute amount.
"""
import argparse
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import pandas as pd

DATA = Path("data/public_datasets")
OUT = Path("qc/fig2/omv_abundance.tsv")
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')
FILES = {"Temecula1": "PHYTO-03-19-0083-R.st1.xlsx",
         "9a5c": "PHYTO-03-19-0083-R.st2.xlsx",
         "Fb7": "PHYTO-03-19-0083-R.st3.xlsx"}
SCORE_COL = "Scaffold Score"
PD_COL = "CDS NumberPD"      # anchors every strain on Temecula1 coordinates


def norm_tag(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--scope", choices=["shared", "all"], default="shared")
    a = p.parse_args()

    frames = {}
    for strain, fname in FILES.items():
        f = DATA / fname
        if not f.exists():
            sys.exit(f"Not found: {f}")
        d = pd.read_excel(f, header=1)
        if SCORE_COL not in d.columns or PD_COL not in d.columns:
            sys.exit(f"{fname}: expected columns '{SCORE_COL}' and '{PD_COL}', got {list(d.columns)}")
        d = d[[PD_COL, SCORE_COL, "Gene product"]].copy()
        d["locus_tag"] = d[PD_COL].map(norm_tag)
        d["score"] = pd.to_numeric(d[SCORE_COL], errors="coerce")
        d = d[d.locus_tag.notna() & d.score.notna()]
        # One strain can list a protein twice (isoforms//duplicate rows); keep the best score.
        d = d.sort_values("score", ascending=False).drop_duplicates("locus_tag")
        frames[strain] = d.set_index("locus_tag")
        print(f"  {strain:<10s} {len(d):4d} proteins with a score")

    sets = [set(f.index) for f in frames.values()]
    shared = set.intersection(*sets)
    union = set.union(*sets)
    print(f"\nDetected in all three strains: {len(shared)}   union: {len(union)}")
    if not shared:
        sys.exit("No proteins shared by all three strains — check the PD column mapping.")

    keep = shared if a.scope == "shared" else None
    rows = []
    for strain, d in frames.items():
        sub = d.loc[sorted(keep)] if keep else d
        total = sub["score"].sum()
        for tag, r in sub.iterrows():
            rows.append(dict(strain=strain, locus_tag=tag,
                             product=str(r.get("Gene product", ""))[:70],
                             score=float(r["score"]),
                             abundance_per_10k=round(10000 * float(r["score"]) / total, 2),
                             scope=a.scope, denominator_n=len(sub)))
        print(f"  {strain:<10s} denominator = {len(sub)} proteins, total score = {total:,.0f}")

    df = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, sep="\t", index=False)
    wide = df.pivot(index="locus_tag", columns="strain", values="abundance_per_10k")
    wide.to_csv(OUT.with_name("omv_abundance_wide.tsv"), sep="\t")

    print(f"\n-> {OUT}\n-> {OUT.with_name('omv_abundance_wide.tsv')}  ({wide.shape[0]} proteins)")

    xyps = {"PD0044": "Xyp2", "PD1055": "Xyp5", "PD1905": "Xyp3",
            "PD0540": "Xyp?", "PD1168": "Xyp?"}
    present = [t for t in xyps if t in wide.index]
    if present:
        print("\nXyp candidates (abundance per 10,000):")
        print(wide.loc[present].rename(index=xyps).round(1).to_string())
    missing = [f"{xyps[t]}/{t}" for t in xyps if t not in wide.index]
    if missing:
        print(f"Not in this table under --scope {a.scope}: {', '.join(missing)}")


if __name__ == "__main__":
    main()
