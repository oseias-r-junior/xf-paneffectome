#!/usr/bin/env python3
"""Figure 1, Panel B -- subspecies of the 103 strains, decided from OUR tree and independent data (user policy, 2026-10-31).

POLICY
------
Interpretations follow the results. morus and sandyi are used where the data and the tree support them. The classification of
Uceda-Campos et al. 2022 (3 subspecies, 94 genomes, Gubbins masking) is NOT imposed: it is carried as a comparison column, so the
discrepancy with the present tree (ClonalFrameML masking, 103 genomes) can be discussed with the strains listed.

EVIDENCE (a strain needs at least one of 1-3; 4 only spreads a label through a supported clade)
------------------------------------------------------------------------------------------
1. ANCHOR      09c anchors / MRCA of anchors (data/strain_subspecies.tsv: fastidiosa, multiplex, pauca).
2. DECLARED     subspecies named in the NCBI organism name (data/ncbi_declared_subspecies.tsv; any of the five names).
3. CLADE        smallest clade of the midpoint-rooted tree containing all seed strains of a subspecies (anchored + declared),
                accepted only if it holds no strain with another subspecies; every unlabelled strain inside takes the label.
4. SUPPORTED    an unlabelled strain takes subspecies X if the LARGEST clade that contains it, has UFBoot >= 95 and whose labelled
                strains are all X (>= 1 of them), has no strain labelled otherwise. Iterated until nothing changes.
If a subspecies' seeds do not form a conflict-free clade (here sandyi), its seeds keep their own label and only (4) spreads it, so
it can end up in SEVERAL separate lineages: that is reported, not hidden.

OUTPUTS
-------
data/strain_subspecies_final.tsv                    accession, strain, subspecies, evidence, support, paper_clade, concordant, ST, country, host, ncbi_declared
figures/itol_fig1B/dataset_colorstrip_subspecies.txt per-strain ring
figures/itol_fig1B/treecolors_subspecies.txt         shading for exact clades of one subspecies (>= 2 strains)
Run from the project root `paper_pan_effectome`, after 15_prepare_itol_package.py (laptop/WSL).
"""
import csv
import importlib.util
from collections import Counter
from pathlib import Path

ROOT = Path.cwd()
REPO = ROOT / "xf-effectome-pangenome"
spec = importlib.util.spec_from_file_location("p15", REPO / "scripts/fig1_pangenome/15_prepare_itol_package.py")
p15 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p15)

TREE = ROOT / "figures/itol_fig1B/tree_midpoint_rooted.nwk"
ALL103 = REPO / "data/strain_subspecies.tsv"       # 103 tips + 09c result ('subspecies' = anchors/MRCA, 'unassigned' otherwise)
NCBI = REPO / "data/ncbi_declared_subspecies.tsv"
PAPER = REPO / "data/uceda2022_clades.tsv"
OUT_TSV = REPO / "data/strain_subspecies_final.tsv"
OUT_DIR = ROOT / "figures/itol_fig1B"
SPS = ("fastidiosa", "multiplex", "pauca", "morus", "sandyi")
COLORS = {"fastidiosa": "#1f77b4", "multiplex": "#2ca02c", "pauca": "#d62728", "morus": "#ff7f0e", "sandyi": "#9467bd", "unassigned": "#d9d9d9"}
LABELS = {s: f"subsp. {s}" for s in SPS} | {"unassigned": "not assigned"}
MIN_SUPPORT = 95


def tips(n):
    return [n[0]] if isinstance(n[0], str) else [t for k in n[0] for t in tips(k)]


def main():
    tree = p15.parse(TREE.read_text())
    nodes = []  # (tipset, node, support)

    def rec(n):
        if isinstance(n[0], str):
            return {n[0]}
        s = set()
        for k in n[0]:
            s |= rec(k)
        try:
            sup = float(n[2]) if n[2] else 0.0
        except ValueError:
            sup = 0.0
        nodes.append((s, n, sup))
        return s
    rec(tree)

    rows = list(csv.DictReader(open(ALL103), delimiter="\t"))
    strain = {r["accession"]: r["strain"] for r in rows}
    anchored = {r["accession"]: r["subspecies"] for r in rows if r["subspecies"] in SPS}
    decl = {r["accession"]: r["declared_subspecies"] for r in csv.DictReader(open(NCBI), delimiter="\t") if r["declared_subspecies"] in SPS}
    paper = {r["accession"]: r for r in csv.DictReader(open(PAPER), delimiter="\t")}
    print("anchored/declared disagreements:", [strain[a] for a in anchored if a in decl and anchored[a] != decl[a]])

    sub, ev = {}, {}
    for a in strain:
        if a in anchored:
            sub[a], ev[a] = anchored[a], "ANCHOR (09c)" + (" + NCBI declared" if decl.get(a) == anchored[a] else "")
        elif a in decl:
            sub[a], ev[a] = decl[a], "NCBI declared"
    seeds_n = {sp: {a for a, s in sub.items() if s == sp} for sp in SPS}

    notes = []
    for sp in SPS:  # 3. smallest clade holding all seeds, only if conflict-free
        seeds = seeds_n[sp]
        if not seeds:
            continue
        clade = min((c for c, _, _ in nodes if seeds <= c), key=len)
        conflict = [a for a in clade if a in sub and sub[a] != sp]
        if conflict:
            notes.append(f"{sp}: its {len(seeds)} seed strains do NOT form a conflict-free clade (smallest clade = {len(clade)} tips with {len(conflict)} strains of other subspecies)")
            continue
        for a in clade:
            if a not in sub:
                sub[a], ev[a] = sp, "CLADE (smallest clade of the subspecies' seeds)"
        notes.append(f"{sp}: seeds {len(seeds)} -> clade of {len(clade)} tips")

    changed = True  # 4. supported pure clades
    while changed:
        changed = False
        for a in strain:
            if a in sub:
                continue
            best = None
            for c, _, sup in nodes:
                if a in c and sup >= MIN_SUPPORT:
                    lab = {sub[x] for x in c if x in sub}
                    if len(lab) == 1 and (best is None or len(c) > len(best[0])):
                        best = (c, next(iter(lab)), sup)
            if best:
                for x in best[0]:
                    if x not in sub:
                        sub[x], ev[x] = best[1], f"SUPPORTED clade (UFBoot {best[2]:g}, {len(best[0])} tips, all labelled {best[1]})"
                        changed = True
    for a in strain:
        sub.setdefault(a, "unassigned")
        ev.setdefault(a, "no evidence")

    s1 = {r["accession"]: r for r in csv.DictReader(open(REPO / "data/strain_metadata_uceda2022_S1.tsv"), delimiter="\t")} if False else {}
    with open(OUT_TSV, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "strain", "subspecies", "evidence", "paper_clade", "paper_subspecies", "agrees_with_paper", "ST", "country", "host", "ncbi_declared"])
        for a in strain:
            pr = paper.get(a)
            agree = "not in paper" if not pr else ("yes" if pr["subspecies"] == sub[a] else "NO")
            w.writerow([a, strain[a], sub[a], ev[a], pr["clade"] if pr else "", pr["subspecies"] if pr else "", agree,
                        pr["ST"] if pr else "", pr["country"] if pr else "", pr["host"] if pr else "", decl.get(a, "")])
    print("\n".join(notes))
    print("totals:", dict(Counter(sub.values())))
    print("evidence:", dict(Counter(e.split(" (")[0].split(" + ")[0] for e in ev.values())))
    dis = [f"{strain[a]} ({sub[a]} vs paper {paper[a]['subspecies']})" for a in strain if a in paper and paper[a]["subspecies"] != sub[a]]
    print(f"strains where our result differs from the paper's clade ({len(dis)}):", dis)
    print("not in the paper:", {strain[a]: sub[a] for a in strain if a not in paper})
    print("unassigned:", [strain[a] for a in strain if sub[a] == "unassigned"])

    ranges = []  # shading: maximal clades made only of one subspecies, >= 2 strains
    for sp in SPS:
        mine = {a for a, s in sub.items() if s == sp}
        pure = [c for c, _, _ in nodes if c <= mine and len(c) >= 2]
        pure = [c for c in pure if not any(c < d for d in pure)]
        for c in sorted(pure, key=lambda x: -len(x)):
            node = next(n for cc, n, _ in nodes if cc == c)
            ranges.append((sp, sorted(tips(node[0][0]))[0], sorted(tips(node[0][1]))[0], len(c)))
        out = mine - set().union(*pure) if pure else mine
        print(f"{sp}: {len(mine)} strains; shaded clades {[r[3] for r in ranges if r[0] == sp]}; strains outside shaded clades: {sorted(strain[a] for a in out)}")

    present = [sp for sp in (*SPS, "unassigned") if sp in set(sub.values())]
    with open(OUT_DIR / "dataset_colorstrip_subspecies.txt", "w") as fh:
        fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tSubspecies\nCOLOR\t#1f77b4\nSTRIP_WIDTH\t30\nMARGIN\t4\n"
                 "BORDER_WIDTH\t0\nSHOW_STRIP_LABELS\t0\nLEGEND_TITLE\tSubspecies\n")
        fh.write("LEGEND_SHAPES\t" + "\t".join("1" for _ in present) + "\n")
        fh.write("LEGEND_COLORS\t" + "\t".join(COLORS[s] for s in present) + "\n")
        fh.write("LEGEND_LABELS\t" + "\t".join(LABELS[s] for s in present) + "\nDATA\n")
        for a in strain:
            fh.write(f"{a}\t{COLORS[sub[a]]}\t{sub[a]}\n")
    with open(OUT_DIR / "treecolors_subspecies.txt", "w") as fh:
        fh.write("TREE_COLORS\nSEPARATOR TAB\nDATA\n")
        for sp, l, r, _ in ranges:
            fh.write(f"{l}|{r}\trange\t{COLORS[sp]}\t{LABELS[sp]}\n")
        for sp, l, r, _ in ranges:
            fh.write(f"{l}|{r}\tclade\t{COLORS[sp]}\tnormal\t2\n")
    print("wrote", OUT_TSV.name, "and the two iTOL files")


if __name__ == "__main__":
    main()
