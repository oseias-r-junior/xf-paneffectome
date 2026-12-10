#!/usr/bin/env python3
"""Figure 1, Panel B -- package for iTOL: the verified tree rooted at its midpoint + the datasets that go with it.

WHY A SEPARATE ROOTING STEP
---------------------------
IQ-TREE writes an arbitrarily rooted tree. 09c_assign_subspecies.py roots at the midpoint, so the figure must use the same root
or the subspecies clades and the drawn tree would not correspond. Rooting here (not in iTOL) makes it reproducible and keeps
the UFBoot support on the right branch: support belongs to a BRANCH, so when the root moves, the labels along the path from
the old root to the new one are moved with their branches (Bio.Phylo.root_at_midpoint does not do this).

WHAT IT WRITES  (figures/itol_fig1B/)
-------------------------------------
tree_midpoint_rooted.nwk            tree for iTOL (103 tips, support = UFBoot, branch lengths = substitutions/site)
dataset_*.txt, labels_*.txt, ...    copies of the datasets chosen for panel B (see PACKAGE below)
checks printed: same tip set, same set of branch splits and supports before/after rooting, and that the three subspecies
groups of data/strain_subspecies.tsv are still exact clades.

Run from the project root `paper_pan_effectome` (the folder that holds figures/ and xf-effectome-pangenome/), laptop/WSL.
"""
import csv
import re
import shutil
from pathlib import Path

ROOT = Path.cwd()
TREE = ROOT / "xf-effectome-pangenome/results/fig1/core_conservative_masked.treefile"
SUBS = ROOT / "xf-effectome-pangenome/data/strain_subspecies.tsv"
ITOL = ROOT / "figures/itol"
OUT = ROOT / "figures/itol_fig1B"
PACKAGE = [  # (file in figures/itol, role)
    "labels_strain_names.txt",
    # dataset_colorstrip_subspecies.txt and treecolors_subspecies.txt are written by 16_extend_subspecies.py (run it after this)
    "dataset_multibar_localization_per1k.txt",
    "dataset_heatmap_localization_per1k.txt",
    "dataset_multibar_localization_raw.txt",
    "dataset_multibar_category.txt",
]


def parse(s):
    """Newick -> nested lists; every node is [children|name, length, support]."""
    s = s.strip().rstrip(";")
    pos = 0

    def num():
        nonlocal pos
        m = re.match(r":([0-9.eE+-]+)", s[pos:])
        if m:
            pos += m.end()
            return float(m.group(1))
        return 0.0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1
            m = re.match(r"[^:,();]*", s[pos:])
            pos += m.end()
            sup = m.group()
            return [kids, num(), sup]
        m = re.match(r"[^:,();]+", s[pos:])
        pos += m.end()
        return [m.group(), num(), ""]
    return node()


def to_graph(root):
    """Undirected graph: edges[(a, b)] = (length, support); leaves are named nodes."""
    adj, cnt = {}, [0]

    def rec(n):
        if isinstance(n[0], str):
            return n[0]
        cnt[0] += 1
        me = f"#{cnt[0]}"
        adj.setdefault(me, {})
        for k in n[0]:
            c = rec(k)
            adj.setdefault(c, {})
            adj[me][c] = (k[1], k[2])
            adj[c][me] = (k[1], k[2])
        return me
    top = rec(root)
    return adj, top


def midpoint(adj):
    leaves = [n for n in adj if not n.startswith("#")]

    def far(src):
        dist, prev, stack = {src: 0.0}, {src: None}, [src]
        while stack:
            u = stack.pop()
            for v, (l, _) in adj[u].items():
                if v not in dist:
                    dist[v], prev[v] = dist[u] + l, u
                    stack.append(v)
        t = max(leaves, key=lambda x: dist[x])
        return t, dist[t], prev
    a, _, _ = far(leaves[0])
    b, d, prev = far(a)
    path = [b]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])
    path.reverse()  # a ... b
    acc, half = 0.0, d / 2
    for u, v in zip(path, path[1:]):
        l = adj[u][v][0]
        if acc + l >= half:
            return u, v, half - acc
        acc += l
    raise RuntimeError("midpoint not found")


def newick_from(adj, u, v, x):
    """Root on edge (u, v) at distance x from u; returns Newick and the support kept on both halves."""
    l, sup = adj[u][v]

    def sub(n, parent):
        kids = [k for k in adj[n] if k != parent]
        if not kids:
            return n
        return "(" + ",".join(f"{sub(k, n)}{adj[n][k][1]}:{adj[n][k][0]:.10f}".replace("}", "") for k in kids) + ")"
    return f"({sub(u, v)}{sup}:{x:.10f},{sub(v, u)}{sup}:{l - x:.10f});"


def splits_with_support(t_root):
    out, alll = {}, set()

    def tips(n):
        if isinstance(n[0], str):
            alll.add(n[0])
            return {n[0]}
        s = set()
        for k in n[0]:
            s |= tips(k)
        return s
    tips(t_root)
    ref = sorted(alll)[0]

    def rec(n):
        if isinstance(n[0], str):
            return {n[0]}
        s = set()
        for k in n[0]:
            s |= rec(k)
        if 1 < len(s) < len(alll) - 1:
            key = frozenset(s) if ref not in s else frozenset(alll - s)
            out.setdefault(key, set()).add(n[2])
        return s
    rec(t_root)
    return out, alll


def clade(root, group):
    found = []

    def rec(n):
        if isinstance(n[0], str):
            return {n[0]}
        s = set()
        for k in n[0]:
            s |= rec(k)
        found.append(s)
        return s
    rec(root)
    return set(group) in found


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    src = parse(TREE.read_text())
    adj, _ = to_graph(src)
    u, v, x = midpoint(adj)
    nwk = newick_from(adj, u, v, x)
    (OUT / "tree_midpoint_rooted.nwk").write_text(nwk + "\n")
    new = parse(nwk)
    s0, t0 = splits_with_support(src)
    s1, t1 = splits_with_support(new)
    print(f"tips: {len(t0)} -> {len(t1)}; same set: {t0 == t1}")
    sup0 = {k: sorted(x for x in v if x) for k, v in s0.items()}
    sup1 = {k: sorted(x for x in v if x) for k, v in s1.items()}
    print(f"branch splits before/after: {len(s0)}/{len(s1)}; identical split sets: {set(s0) == set(s1)}; "
          f"split with a different support: {sum(1 for k in sup0 if k in sup1 and sup0[k] != sup1[k])}")
    rows = list(csv.DictReader(open(SUBS), delimiter="\t"))
    for sp in sorted({r["subspecies"] for r in rows if r["subspecies"] and r["subspecies"].lower() != "unassigned"}):
        g = [r["accession"] for r in rows if r["subspecies"] == sp and r["accession"] in t1] or \
            [r["strain"] for r in rows if r["subspecies"] == sp and r["strain"] in t1]
        print(f"  subspecies {sp}: {len(g)} tips, exact clade on the rooted tree: {clade(new, g)}")
    for f in PACKAGE:
        shutil.copy2(ITOL / f, OUT / f)
    # the per-1,000-genes bars were written as integers upstream; rewrite them with one decimal from the counts table
    # (mitochondria spans only 6.2-10.7 per 1,000 genes, so integer rounding hides real variation)
    counts = {r["accession"]: r for r in csv.DictReader(open(ROOT / "figures/fig1_panelB_counts.tsv"), delimiter="\t")}
    f = OUT / "dataset_multibar_localization_per1k.txt"
    head = f.read_text().split("DATA\n")[0]
    with open(f, "w") as fh:
        fh.write(head + "DATA\n")
        for a in sorted(counts):
            c = counts[a]
            fh.write(f"{a}\t{float(c['Chloroplast_per1k']):.1f}\t{float(c['Nucleus_per1k']):.1f}\t{float(c['Mitochondria_per1k']):.1f}\n")
    print(f"multibar per 1,000 genes rewritten with one decimal for {len(counts)} strains")
    # one heatmap per localisation, each with its OWN colour scale: with a single scale the mitochondria ring (6-11 per 1,000
    # genes) looks uniformly pale next to chloroplast (32-48), although it varies as much in relative terms (CV 15 % vs 10 %)
    for cls, color in (("Chloroplast", "#2a9d8f"), ("Nucleus", "#457b9d"), ("Mitochondria", "#e63946")):
        vals = {a: float(counts[a][f"{cls}_per1k"]) for a in counts}
        with open(OUT / f"dataset_heatmap_{cls.lower()}_per1k.txt", "w") as fh:
            fh.write(f"DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\t{cls} per 1,000 genes\nCOLOR\t{color}\nFIELD_LABELS\t{cls}\n"
                     f"STRIP_WIDTH\t40\nMARGIN\t3\nCOLOR_NAN\t#d9d9d9\nUSE_MID_COLOR\t0\nCOLOR_MIN\t#ffffff\nCOLOR_MAX\t{color}\n"
                     f"AUTO_LEGEND\t1\nSHOW_LABELS\t0\nDATA\n")
            for a in sorted(vals):
                fh.write(f"{a}\t{vals[a]:.2f}\n")
        print(f"  {cls}: {min(vals.values()):.1f}-{max(vals.values()):.1f} per 1,000 genes -> dataset_heatmap_{cls.lower()}_per1k.txt")
    print("package ->", OUT)


if __name__ == "__main__":
    main()
