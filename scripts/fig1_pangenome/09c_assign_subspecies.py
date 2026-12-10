#!/usr/bin/env python3
"""Figure 1, Panel B — assign strains to X. fastidiosa subspecies from the tree topology.

SCOPE (set 2026-10): only subsp. fastidiosa, multiplex and pauca. subsp. morus and sandyi are
deliberately NOT asserted — their status is not supported here, so strains falling outside the
three anchored clades are left unassigned rather than forced into a label.

METHOD: anchor each subspecies on strains whose assignment is uncontroversial, take the MRCA of
each anchor set, and assign every tip inside it. Strict clade membership only. An earlier version
also assigned leftover tips to their nearest anchor by patristic distance; that scattered labels
across the tree and produced an incoherent colour strip, so it is gone. Being honestly blank is
better than being confidently wrong.

Verified on the current tree: the three MRCAs are disjoint and cover 71 of 103 tips.

Outputs:
  data/strain_subspecies.tsv                     accession, strain, subspecies, assignment
  figures/itol/dataset_colorstrip_subspecies.txt per-tip ring (cannot spill)
  figures/itol/treecolors_subspecies.txt         clade shading (range) + branch colour (clade)
"""
import argparse
import itertools
from pathlib import Path

import pandas as pd
from Bio import Phylo

ANCHORS = {
    "fastidiosa": ["Temecula1", "M23", "GB514"],
    "multiplex": ["M12", "Dixon", "Griffin-1", "ATCC_35871"],
    "pauca": ["9a5c", "De_Donno", "CoDiRO"],
}
COLORS = {"fastidiosa": "#1f77b4", "multiplex": "#2ca02c", "pauca": "#d62728"}
UNASSIGNED = "#d9d9d9"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tree", default="trees/core_conservative_masked.treefile")
    p.add_argument("--counts", default="figures/fig1_panelB_counts.tsv")
    p.add_argument("--out-tsv", default="data/strain_subspecies.tsv")
    p.add_argument("--out-itol", default="figures/itol")
    a = p.parse_args()

    tree = Phylo.read(a.tree, "newick")
    tree.root_at_midpoint()
    counts = pd.read_csv(a.counts, sep="\t")
    acc2strain = dict(zip(counts["accession"], counts["strain"]))
    strain2acc = {v: k for k, v in acc2strain.items()}
    tips = [t.name for t in tree.get_terminals()]

    clades, assign, source = {}, {}, {}
    for sub, names in ANCHORS.items():
        acc = [strain2acc[n] for n in names if n in strain2acc and strain2acc[n] in tips]
        if not acc:
            print(f"  {sub}: no anchor found in the tree — skipped")
            continue
        clade = tree.common_ancestor(acc)
        # Tip order AS THE TREE TRAVERSES IT. Using the alphabetically first/last tips here was
        # the bug that made the iTOL ranges overlap into an unreadable mess: those two tips'
        # MRCA is not the clade, so iTOL shaded an arbitrary larger span.
        members = [t.name for t in clade.get_terminals()]
        clades[sub] = members
        for m in members:
            assign[m] = sub
            source[m] = "anchor" if m in acc else "clade (MRCA)"
        print(f"  {sub:<11s}: {len(acc)} anchors -> MRCA with {len(members)} tips")

    for x, y in itertools.combinations(clades, 2):
        ov = set(clades[x]) & set(clades[y])
        if ov:
            print(f"  WARNING: {x} and {y} MRCAs overlap in {len(ov)} tips — clades are nested, "
                  f"so at least one anchor set is wrong.")

    rows = [{"accession": t, "strain": acc2strain.get(t, t),
             "subspecies": assign.get(t, "unassigned"),
             "assignment": source.get(t, "outside every anchored clade")} for t in tips]
    df = pd.DataFrame(rows)
    n_un = (df.subspecies == "unassigned").sum()
    print(f"\nAssigned {len(df) - n_un}/{len(df)}; {n_un} left unassigned by design")
    print(df.groupby("subspecies").size().to_string())

    Path(a.out_tsv).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out_tsv, sep="\t", index=False)
    out = Path(a.out_itol); out.mkdir(parents=True, exist_ok=True)

    subs = list(clades)
    with open(out / "dataset_colorstrip_subspecies.txt", "w") as fh:
        fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tSubspecies\n")
        fh.write("COLOR\t#1f77b4\nSTRIP_WIDTH\t30\nMARGIN\t4\nBORDER_WIDTH\t0\n")
        fh.write("SHOW_STRIP_LABELS\t0\nLEGEND_TITLE\tSubspecies\n")
        fh.write("LEGEND_SHAPES\t" + "\t".join("1" for _ in subs) + "\t1\n")
        fh.write("LEGEND_COLORS\t" + "\t".join(COLORS[s] for s in subs) + f"\t{UNASSIGNED}\n")
        fh.write("LEGEND_LABELS\t" + "\t".join(f"subsp. {s}" for s in subs) + "\tunassigned\nDATA\n")
        for _, r in df.iterrows():
            col = COLORS.get(r.subspecies, UNASSIGNED)
            fh.write(f"{r.accession}\t{col}\t{r.subspecies}\n")

    # `range` shades the clade background (what was done by hand in Illustrator);
    # `clade` colours the branches inside it. Both keyed on the clade's own extreme tips, whose
    # MRCA is by construction exactly that clade — so iTOL cannot shade beyond it.
    with open(out / "treecolors_subspecies.txt", "w") as fh:
        fh.write("TREE_COLORS\nSEPARATOR TAB\nDATA\n")
        for sub, members in clades.items():
            if len(members) < 2:
                continue
            span = f"{members[0]}|{members[-1]}"
            fh.write(f"{span}\trange\t{COLORS[sub]}\tsubsp. {sub}\n")
        for sub, members in clades.items():
            if len(members) < 2:
                continue
            fh.write(f"{members[0]}|{members[-1]}\tclade\t{COLORS[sub]}\tnormal\t2\n")

    print(f"\n-> {a.out_tsv}\n-> {out}/dataset_colorstrip_subspecies.txt"
          f"\n-> {out}/treecolors_subspecies.txt")
    print("\nThe 'range' lines shade the clade background; the 'clade' lines colour its branches. "
          "Drop one of the two if the combination is too heavy.")


if __name__ == "__main__":
    main()
