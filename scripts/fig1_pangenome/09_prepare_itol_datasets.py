"""
Figure 1, Panel B — annotation rings for the circular strain phylogeny.

WHAT THIS PRODUCES
------------------
For each of the 103 strains (= tree tips), how many of the 421 effector candidates it carries,
broken down by predicted host-organelle localisation. Output as iTOL annotation files plus a tidy
TSV that 09b_circular_tree_ggtree.R consumes, so the same numbers drive both renderings.

WHY NOT THE PREVIOUS VERSION
----------------------------
The earlier script emitted rows keyed by PROTEIN (the 421 candidates). The tree tips are GENOMES
(103 strains). iTOL silently ignores rows whose label is not a tip, so that version would have
produced an unannotated tree with no error message.

THE THREE JOINS, ALL VERIFIED ON THE REAL DATA (2026-10)
--------------------------------------------------------
1. candidate -> gene family   `SB_hypothetical.pangenome_group_gene` -> `absence_presence_ROARY.Gene`
                              421/421 match.
2. candidate -> localisation  `SB_hypothetical.PsortP` already holds the curated call. (Joining to
                              the standalone PsortP sheet instead only covers 331/421 — it is keyed
                              by a different representative sequence. Do not use it.)
3. strain column -> accession Derived from the locus tags stored IN the matrix cells: a cell in
                              column `Strain9a5c` contains `GCF_000006725_01044`, so the prefix is
                              the accession. 103/103 recovered, and they match
                              data/primary_genome_accessions.txt exactly. No NCBI lookup needed.

A NOTE ON THE FOURTH RING
-------------------------
The plan called for four rings: nucleus, mitochondria, chloroplast, and cytosol for candidates not
assigned to an organelle. On the real data the fourth ring would be EMPTY: all 421 candidates carry
an organelle call (Chloroplast 253, Nucleus 105, Mitochondria 63), because the funnel's
`Subcellular_Localization` step already removed everything else upstream. So this script emits the
three real classes, and offers `--fourth-ring category` to add a genuinely informative fourth ring
(core / accessory / singleton), which pairs naturally with a phylogeny. See FOURTH_RING below.

Run on: laptop.
"""
import argparse
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

XNP = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
MASTER = Path("effector_candidates_main_tables/pangenome_reference_gene_with_PD_curated.xlsx")
ACCESSIONS = Path("xf-effectome-pangenome/data/primary_genome_accessions.txt")
OUT_ITOL = Path("figures/itol")
OUT_TSV = Path("figures/fig1_panelB_counts.tsv")

CANDIDATE_SHEET = "SB_hypothetical"   # the 421
ROARY_META_COLS = 14                  # Roary writes 14 metadata columns before the strain columns

CLASS_COLORS = {
    "Chloroplast": "#2a9d8f",
    "Nucleus": "#457b9d",
    "Mitochondria": "#e63946",
}
CATEGORY_COLORS = {
    "core genome": "#264653",
    "accessory genome": "#e9c46a",
    "singleton": "#f4a261",
}


def load_candidates() -> pd.DataFrame:
    df = pd.read_excel(XNP, CANDIDATE_SHEET).drop_duplicates("gene_name")
    df = df[df["gene_name"].notna()]
    need = {"gene_name", "pangenome_group_gene", "PsortP", "pangenome_category"}
    missing = need - set(df.columns)
    if missing:
        sys.exit(f"{CANDIDATE_SHEET} is missing columns: {sorted(missing)}")
    df = df[df["PsortP"].notna()]
    print(f"Candidates: {len(df)}")
    print("  localisation:", dict(Counter(df["PsortP"])))
    print("  pangenome category:", dict(Counter(df["pangenome_category"].dropna())))
    return df


def load_presence() -> tuple[pd.DataFrame, dict]:
    ap = pd.read_excel(MASTER, "absence_presence_ROARY")
    strain_cols = list(ap.columns)[ROARY_META_COLS:]
    print(f"\nPresence/absence matrix: {ap.shape[0]} families x {len(strain_cols)} strains")

    # Recover strain -> accession from the locus tags stored in the cells.
    mapping = {}
    for s in strain_cols:
        pref = Counter()
        for v in ap[s].dropna().astype(str).head(300):
            m = re.match(r"^(.*)_\d+$", v.strip().split()[0])
            if m:
                pref[m.group(1)] += 1
        if pref:
            mapping[s] = pref.most_common(1)[0][0]
    print(f"Strain -> accession recovered for {len(mapping)}/{len(strain_cols)} columns")

    if ACCESSIONS.exists():
        want = {ln.strip() for ln in open(ACCESSIONS) if ln.strip()}
        got = set(mapping.values())
        if got != want:
            print(f"  WARNING: {len(want - got)} expected accessions absent, "
                  f"{len(got - want)} unexpected. e.g. {sorted(want - got)[:3]}")
        else:
            print(f"  All {len(want)} accessions match data/primary_genome_accessions.txt")
    return ap, mapping


def build_counts(cand, ap, mapping) -> pd.DataFrame:
    ap_idx = ap.set_index("Gene")
    groups = cand["pangenome_group_gene"].astype(str)
    found = groups[groups.isin(ap_idx.index)]
    if len(found) != len(groups):
        print(f"  WARNING: {len(groups) - len(found)} candidate groups absent from the matrix")

    rows = []
    for strain_col, accession in mapping.items():
        sub = cand[groups.isin(ap_idx.index)].copy()
        present = ap_idx.loc[sub["pangenome_group_gene"].astype(str), strain_col].notna().values
        sub = sub[present]
        row = {"accession": accession, "strain": re.sub(r"^Strain", "", strain_col),
               "total": len(sub),
               # Total gene families in this strain — the denominator for normalisation, and the
               # confounder check below.
               "genes_total": int(ap[strain_col].notna().sum())}
        for cls in CLASS_COLORS:
            row[cls] = int((sub["PsortP"] == cls).sum())
        for cat in CATEGORY_COLORS:
            row[cat] = int((sub["pangenome_category"] == cat).sum())
        rows.append(row)
    df = pd.DataFrame(rows).sort_values("accession").reset_index(drop=True)

    # Normalised counts: candidates per 1,000 gene families.
    for cls in list(CLASS_COLORS) + ["total"]:
        df[f"{cls}_per1k"] = (1000 * df[cls] / df["genes_total"]).round(2)

    print(f"\nPer-strain candidate counts: min={df['total'].min()}, "
          f"median={int(df['total'].median())}, max={df['total'].max()}")
    print(f"Gene families per strain:    min={df['genes_total'].min()}, "
          f"median={int(df['genes_total'].median())}, max={df['genes_total'].max()}")

    # ---- confounder check -------------------------------------------------------------------
    # Raw candidate counts track how many genes a strain has at all. Verified on this data:
    # r = 0.93, i.e. ~87% of the variance in raw counts is explained by genome gene content, not
    # by effector biology. Plotting raw counts alone risks presenting assembly completeness and
    # genome size as an effector result. The normalised rings are the honest default; the raw
    # ones are still written so both can be compared.
    r = df["genes_total"].corr(df["total"])
    print(f"\nConfounder check — raw candidates vs. total gene families: r = {r:.3f} "
          f"({100 * r * r:.0f}% of variance)")
    if abs(r) > 0.6:
        print("  Raw counts are largely a function of genome gene content. Prefer the *_per1k "
              "rings, or report both and say so in the legend.")
    if df["total"].nunique() == 1:
        print("  NOTE: every strain carries the same number — the rings will look uniform.")
    return df


def itol_multibar(df, fields, colors, label, path):
    with open(path, "w") as fh:
        fh.write("DATASET_MULTIBAR\nSEPARATOR TAB\n")
        fh.write(f"DATASET_LABEL\t{label}\n")
        fh.write(f"COLOR\t{colors[0]}\n")
        fh.write("FIELD_COLORS\t" + "\t".join(colors) + "\n")
        fh.write("FIELD_LABELS\t" + "\t".join(fields) + "\n")
        fh.write("LEGEND_TITLE\t" + label + "\n")
        fh.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(fields)) + "\n")
        fh.write("LEGEND_COLORS\t" + "\t".join(colors) + "\n")
        fh.write("LEGEND_LABELS\t" + "\t".join(fields) + "\n")
        fh.write("ALIGN_FIELDS\t0\nSHOW_VALUE\t0\nDATA\n")
        for _, r in df.iterrows():
            fh.write(r["accession"] + "\t" + "\t".join(str(int(r[f])) for f in fields) + "\n")
    print(f"  {path}")


def itol_simplebar(df, field, color, path):
    with open(path, "w") as fh:
        fh.write("DATASET_SIMPLEBAR\nSEPARATOR TAB\n")
        fh.write(f"DATASET_LABEL\t{field}\nCOLOR\t{color}\n")
        fh.write("WIDTH\t120\nMARGIN\t5\nDATA\n")
        for _, r in df.iterrows():
            fh.write(f"{r['accession']}\t{int(r[field])}\n")
    print(f"  {path}")


def itol_heatmap(df, fields, path, label, colors=("#ffffcc", "#fd8d3c", "#800026")):
    """Concentric heatmap rings — intensity encodes magnitude.

    Preferred over bar rings here: bars need radial space proportional to their values, which
    squeezes the tree into the middle of the figure. A heatmap ring is a fixed-width band, so the
    tree keeps its area and the metadata still reads at a glance.

    Default palette is sequential warm (pale yellow -> orange -> dark red). For a cool palette use
    ("#f7fbff", "#6baed6", "#4a1486"). COLOR_MIN/MID/MAX are iTOL's three-point gradient.
    """
    with open(path, "w") as fh:
        fh.write("DATASET_HEATMAP\nSEPARATOR TAB\n")
        fh.write(f"DATASET_LABEL\t{label}\n")
        fh.write(f"COLOR\t{colors[1]}\n")
        fh.write("FIELD_LABELS\t" + "\t".join(f.replace("_per1k", "") for f in fields) + "\n")
        fh.write("STRIP_WIDTH\t45\nMARGIN\t8\n")
        fh.write("COLOR_NAN\t#d9d9d9\nUSE_MID_COLOR\t1\n")
        fh.write(f"COLOR_MIN\t{colors[0]}\nCOLOR_MID\t{colors[1]}\nCOLOR_MAX\t{colors[2]}\n")
        # Scale each ring across its own range so low-variance classes stay legible.
        fh.write("AUTO_LEGEND\t1\nSHOW_LABELS\t0\nDATA\n")
        for _, r in df.iterrows():
            fh.write(r["accession"] + "\t" + "\t".join(f"{float(r[f]):.2f}" for f in fields) + "\n")
    print(f"  {path}")


def itol_labels(df, path):
    """Rename tips from accession to readable strain name."""
    with open(path, "w") as fh:
        fh.write("LABELS\nSEPARATOR TAB\nDATA\n")
        for _, r in df.iterrows():
            fh.write(f"{r['accession']}\t{r['strain']}\n")
    print(f"  {path}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tree", default=None,
                   help="Optional treefile; if given, tip labels are checked against the datasets.")
    p.add_argument("--fourth-ring", choices=["none", "category"], default="category",
                   help="The planned 'cytosol' ring is empty on this data (see module docstring). "
                        "'category' substitutes core/accessory/singleton counts.")
    args = p.parse_args()

    for f in (XNP, MASTER):
        if not f.exists():
            sys.exit(f"Not found: {f}\nRun from the directory containing "
                     f"effector_candidates_main_tables/.")

    cand = load_candidates()
    ap, mapping = load_presence()
    df = build_counts(cand, ap, mapping)

    OUT_ITOL.mkdir(parents=True, exist_ok=True)
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"\nTidy table -> {OUT_TSV}")

    print("iTOL files:")
    classes = list(CLASS_COLORS)
    colors = [CLASS_COLORS[c] for c in classes]

    # RECOMMENDED: heatmap rings of the normalised values. Fixed-width bands, so the tree is not
    # squeezed, and intensity reads as magnitude.
    itol_heatmap(df, [f"{c}_per1k" for c in classes],
                 OUT_ITOL / "dataset_heatmap_localization_per1k.txt",
                 "Candidates per 1,000 genes")
    itol_heatmap(df, [f"{c}_per1k" for c in classes],
                 OUT_ITOL / "dataset_heatmap_localization_per1k_cool.txt",
                 "Candidates per 1,000 genes (cool palette)",
                 colors=("#f7fbff", "#6baed6", "#4a1486"))
    itol_heatmap(df, ["genes_total"],
                 OUT_ITOL / "dataset_heatmap_genome_gene_count.txt",
                 "Gene families per genome", colors=("#f7f7f7", "#969696", "#252525"))

    # Bar versions kept for comparison.
    itol_multibar(df, [f"{c}_per1k" for c in classes], colors,
                  "Candidates per 1,000 genes",
                  OUT_ITOL / "dataset_multibar_localization_per1k.txt")
    # Raw counts, for comparison.
    itol_multibar(df, classes, colors,
                  "Candidate localisation (raw counts)",
                  OUT_ITOL / "dataset_multibar_localization_raw.txt")
    for cls in classes:
        itol_simplebar(df, f"{cls}_per1k", CLASS_COLORS[cls],
                       OUT_ITOL / f"dataset_simplebar_{cls.lower()}_per1k.txt")
    itol_simplebar(df, "genes_total", "#888888",
                   OUT_ITOL / "dataset_simplebar_genome_gene_count.txt")
    if args.fourth_ring == "category":
        cats = list(CATEGORY_COLORS)
        itol_multibar(df, cats, [CATEGORY_COLORS[c] for c in cats],
                      "Pangenome category", OUT_ITOL / "dataset_multibar_category.txt")
    itol_labels(df, OUT_ITOL / "labels_strain_names.txt")

    if args.tree:
        tips = set(re.findall(r"[(,]\s*([^(),:]+):", open(args.tree).read()))
        ours = set(df["accession"])
        print(f"\nTree check: {len(tips)} tips; {len(tips & ours)} matched, "
              f"{len(tips - ours)} tips without annotation, {len(ours - tips)} rows without a tip")
        if tips - ours:
            print("  unmatched tips e.g.", sorted(tips - ours)[:5])

    print("\nNext: upload the treefile to https://itol.embl.de, switch to Circular mode, then drag "
          "each file from figures/itol/ onto the tree. iTOL template keys change between versions "
          "— if a ring does not render, compare against the current template on the iTOL help page.")


if __name__ == "__main__":
    main()
