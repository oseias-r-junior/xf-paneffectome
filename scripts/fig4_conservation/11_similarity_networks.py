#!/usr/bin/env python3
"""Similarity networks of the Xyps: distance between nodes = dissimilarity (1 - similarity).

Nodes: one protein per species of the conservation panel, chosen by the strongest evidence layer
    blast   BLASTP strong call of 03_run_conservation.py (>= 50 % identity, E <= 1e-10, coverage >= 65 %)
    profile jackhmmer iterative profile search, paper filter (07b)
    tm      structure only: model(s) with mean TM-score >= 0.5 to the Xyp (TM-align, Foldseek)
    domain  carries the full Pfam domain architecture of the Xyp (hmmsearch, GA cut-off), nothing stronger
Pair similarity (0..1) = max(BLASTP identity x coverage, mean TM-score of the two models). Pfam domains decide
NODE MEMBERSHIP and edge type but not distances (sharing a domain would put all family members at distance 0).
Pairs with no measurable similarity get a floor (Xyp-profile node 0.15, domain-only node 0.08, other 0.05).
Layout: weighted stress majorization (SMACOF) of D = 1 - similarity, so edge LENGTH reads as similarity: short edge =
similar, long edge = dissimilar. The stress is printed; large stress means some distances cannot be drawn faithfully
in 2-D. Edges drawn (only pairs with evidence): the minimum spanning tree plus each node's --knn strongest links.
Edge style = evidence for the link: solid dark = sequence (BLASTP paper filter or jackhmmer profile), dashed = both
proteins carry the Pfam domain of the Xyp, light solid = TM-score >= 0.5. Only pairs with evidence are drawn.
Nodes are plain circles coloured by niche; model origin (AlphaFold DB / ESMFold / none) is in the nodes TSV.
Outputs (results/fig4/): similarity_<Xyp>.{png,svg}, similarity_<Xyp>_{nodes,edges}.tsv,
fig_similarity_networks.png, similarity_by_niche.tsv.
"""
import argparse
import csv
import importlib.util
import math
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results/fig4"
spec = importlib.util.spec_from_file_location("net06", HERE / "06_build_networks.py")
n06 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(n06)
slug, code, read_fasta, union_len = n06.slug, n06.code, n06.read_fasta, n06.union_len
PALETTE, NICHE_EN, FMT = n06.PALETTE, n06.NICHE_EN, n06.FMT
XYP_MODEL = {"Xyp2": "AF-B2I673-F1-model_v6", "Xyp3": "AF-B2I978-F1-model_v6", "Xyp4": "AF-B2I5M5-F1-model_v6", "Xyp5": "AF-B2I5A4-F1-model_v6"}
MARK = {"blast": "o", "profile": "s", "tm": "D", "domain": "^", "xyp": "o"}
XYP_DOM = {"Xyp2": {"Patatin"}, "Xyp3": {"Histone_HNS"}, "Xyp4": {"FKBP_N", "FKBP_C"}, "Xyp5": {"Slp"}}
FLOOR = {"seq": 0.30, "profile": 0.30, "domain": 0.20}
TM_LO, TM_HI = 0.05, 0.15  # structure-only links: TM-score 0.5 -> 1.0 mapped to similarity 0.05 -> 0.15 (longest edges)


def blast_pairs(bin_, faa, tag):
    db = RES / f"sim_{tag}"
    subprocess.run([f"{bin_}/makeblastdb", "-dbtype", "prot", "-in", str(faa), "-out", str(db), "-logfile", "/dev/null"], check=True, capture_output=True)
    out = RES / f"sim_{tag}.tsv"
    subprocess.run([f"{bin_}/blastp", "-query", str(faa), "-db", str(db), "-out", str(out), "-outfmt", FMT, "-evalue", "1e-3", "-max_target_seqs", "1000"], check=True, capture_output=True)
    hs = defaultdict(list)
    for line in open(out):
        f = line.rstrip("\n").split("\t")
        if f[0] != f[1]:
            hs[(f[0], f[1])].append((float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[8]), int(f[9]), float(f[10])))
    w, ok = {}, set()
    for (q, s), h in hs.items():
        aln = sum(x[1] for x in h)
        idt = sum(x[0] * x[1] for x in h) / aln / 100
        qc = union_len([(x[2], x[3]) for x in h]) / h[0][4]
        sc = union_len([(x[5], x[6]) for x in h]) / h[0][7]
        key = tuple(sorted((q, s)))
        w[key] = max(w.get(key, 0), idt * min(qc, sc))
        if min(x[8] for x in h) <= 1e-10 and min(qc, sc) >= 0.65:
            ok.add(key)
    return w, ok


def smacof(D, iters=800, seed=3):
    n = len(D)
    W = 1.0 / np.maximum(D, 0.05) ** 2
    np.fill_diagonal(W, 0)
    V = -W.copy()
    np.fill_diagonal(V, W.sum(1))
    Vp = np.linalg.pinv(V)
    rng = np.random.default_rng(seed)
    J = np.eye(n) - 1.0 / n
    ev, evec = np.linalg.eigh(-0.5 * J @ (D ** 2) @ J)
    X = evec[:, -2:] * np.sqrt(np.maximum(ev[-2:], 1e-9)) + rng.normal(0, 1e-3, (n, 2))
    for _ in range(iters):
        dist = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)) + 1e-9
        B = -W * D / dist
        np.fill_diagonal(B, 0)
        np.fill_diagonal(B, -B.sum(1))
        Xn = Vp @ B @ X
        if np.abs(Xn - X).max() < 1e-7:
            X = Xn
            break
        X = Xn
    dist = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    iu = np.triu_indices(n, 1)
    stress = math.sqrt((W[iu] * (dist[iu] - D[iu]) ** 2).sum() / (W[iu] * D[iu] ** 2).sum())
    return X, stress


def mst(D):
    n = len(D)
    inT, edges = {0}, []
    best = {j: (D[0, j], 0) for j in range(1, n)}
    while best:
        j = min(best, key=lambda k: best[k][0])
        edges.append((best[j][1], j))
        inT.add(j)
        del best[j]
        for k in best:
            if D[j, k] < best[k][0]:
                best[k] = (D[j, k], j)
    return edges


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast-bin", default="/usr/bin")
    ap.add_argument("--tm-min", type=float, default=0.5)
    ap.add_argument("--knn", type=int, default=3, help="each node keeps its k strongest evidenced links (plus the spanning tree)")
    a = ap.parse_args()

    proteome = read_fasta(RES / "all_proteomes.faa")
    queries = read_fasta(RES / "xyp_queries.faa")
    blast_rows = list(csv.DictReader(open(RES / "conservation_blast.tsv"), delimiter="\t"))
    niche_of = {r["species"]: r["niche"] for r in blast_rows}
    role_of = {r["species"]: r["role"] for r in blast_rows}
    sp_of = {slug(s): s for s in niche_of}
    models = {r["protein"]: Path(r["model_file"]).stem for r in csv.DictReader(open(RES / "pool_models.tsv"), delimiter="\t")
              if r["model_file"] and r["status"] in ("ok", "esmfold")}
    tm = {}
    tmf = RES / "pool_tmalign.tsv"
    for line in open(tmf):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 5 and c[0] != c[1]:
            tm.setdefault(tuple(sorted((c[0], c[1]))), []).append((float(c[3]) + float(c[4])) / 2)
    tm = {k: sum(v) / len(v) for k, v in tm.items()}
    prof = {}
    for r in csv.DictReader(open(RES / "profile_hits.tsv"), delimiter="\t"):
        prof[(r["xyp"], r["target"])] = float(r["evalue"])

    fig_data, niche_rows = {}, []
    doms = {}
    npf = defaultdict(set)  # full Pfam annotation of the node proteins (jobs/pfam_nodes.slurm), if available
    pf = RES / "node_pfam.domtbl"
    if pf.exists():
        for line in open(pf):
            if not line.startswith("#"):
                f = line.split()
                npf[f[3]].add(f[0])
    npf = dict(npf) if pf.exists() else {}
    for xyp in XYP_MODEL:
        pool = {}
        for r in csv.DictReader(open(RES / f"pool_{xyp}.tsv"), delimiter="\t"):
            pool[r["protein"]] = set(r["layers"].split(","))
            if r["domains"]:
                doms[r["protein"]] = set(r["domains"].split(",")) & XYP_DOM[xyp]
        pfa = RES / f"sim_pool_{xyp}.faa"
        with open(pfa, "w") as fh:
            fh.write(f">{xyp}\n{queries[xyp]}\n")
            for pid in pool:
                fh.write(f">{pid}\n{proteome[pid]}\n")
        wx, _ = blast_pairs(a.blast_bin, pfa, f"poolx_{xyp}")

        def sim_x(pid):
            wb = wx.get(tuple(sorted((xyp, pid))), 0.0)
            t = tm.get(tuple(sorted((XYP_MODEL[xyp], models.get(pid, "")))), 0.0)
            return wb, t

        doms[xyp] = set(XYP_DOM[xyp])
        by_sp = defaultdict(list)
        for pid, fl in pool.items():
            sp = sp_of.get(pid.split("|")[0])
            if sp and not role_of.get(sp, "").startswith("positive"):
                by_sp[sp].append((pid, fl))
        nodes = [dict(id=xyp, label=xyp, species="Xylella fastidiosa", niche="", tier="xyp", has_model=True, model="AlphaFold DB")]
        for sp, plist in sorted(by_sp.items()):
            pick, tier = None, None
            cand = [(pid, fl) for pid, fl in plist if "blast_strong" in fl]
            if cand:
                pick, tier = max(cand, key=lambda x: sim_x(x[0])[0])[0], "blast"
            if pick is None:
                cand = [(pid, fl) for pid, fl in plist if "profile_pass" in fl]
                if cand:
                    pick, tier = min(cand, key=lambda x: prof.get((xyp, x[0]), 1e9))[0], "profile"
            if pick is None:
                cand = [(pid, fl) for pid, fl in plist if sim_x(pid)[1] >= a.tm_min]
                if cand:
                    pick, tier = max(cand, key=lambda x: sim_x(x[0])[1])[0], "tm"
            if pick is None:
                cand = [(pid, fl) for pid, fl in plist if "domain_full" in fl]
                if cand:
                    pick, tier = max(cand, key=lambda x: (sim_x(x[0])[1], sim_x(x[0])[0]))[0], "domain"
            if pick:
                nodes.append(dict(id=pick, label=code(sp), species=sp, niche=niche_of[sp], tier=tier, has_model=pick in models, model=("ESMFold" if models.get(pick, "").startswith("ESM-") else "AlphaFold DB") if pick in models else "none"))
        n = len(nodes)
        nfa = RES / f"sim_nodes_{xyp}.faa"
        with open(nfa, "w") as fh:
            for nd in nodes:
                fh.write(f">{nd['id']}\n{queries[xyp] if nd['id'] == xyp else proteome[nd['id']]}\n")
        wb, okb = blast_pairs(a.blast_bin, nfa, f"nodes_{xyp}")
        S = np.zeros((n, n))
        src = [[""] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                b = wb.get(tuple(sorted((nodes[i]["id"], nodes[j]["id"]))), 0.0)
                mi = XYP_MODEL[xyp] if i == 0 else models.get(nodes[i]["id"], "")
                mj = models.get(nodes[j]["id"], "")
                t = tm.get(tuple(sorted((mi, mj))), 0.0) if mi and mj else 0.0
                if npf:
                    dom_i, dom_j = npf.get(nodes[i]["id"], set()), npf.get(nodes[j]["id"], set())
                else:
                    dom_i, dom_j = doms.get(nodes[i]["id"], set()), doms.get(nodes[j]["id"], set())
                key = tuple(sorted((nodes[i]["id"], nodes[j]["id"])))
                # edge class: sequence > profile (Xyp link) > structure (TM >= --tm-min) > shared Pfam only.
                # Lengths follow the level of homology: sequence shortest, then Pfam, structure LONGEST (it carries
                # no sequence homology). A pair with TM >= 0.5 is drawn as structure even if it also shares Pfam.
                if key in okb:
                    how, s = "seq", max(b, FLOOR["seq"])
                elif i == 0 and nodes[j]["tier"] == "profile":
                    how, s = "seq", max(b, FLOOR["profile"])
                elif t >= a.tm_min:
                    how, s = "tm", TM_LO + (TM_HI - TM_LO) * (t - a.tm_min) / (1 - a.tm_min)
                elif dom_i & dom_j:
                    how, s = "dom", max(b, FLOOR["domain"])
                else:
                    how, s = "", max(b, 0.05)
                S[i, j] = S[j, i] = min(s, 0.98)
                src[i][j] = src[j][i] = how
        D = 1 - S
        np.fill_diagonal(D, 0)
        X, stress = smacof(D)
        Dm = np.where(np.array([[bool(src[i][j]) for j in range(n)] for i in range(n)]), D, 9.0)
        np.fill_diagonal(Dm, 0)
        edges = {(min(i, j), max(i, j)) for i, j in mst(Dm)}
        for i in range(n):
            nb = sorted((j for j in range(n) if j != i and src[i][j]), key=lambda j: -S[i, j])[:a.knn]
            edges |= {(min(i, j), max(i, j)) for j in nb}
            for cls in ("tm", "dom"):  # weakest evidence would never rank in the top k: keep each node's best link of each
                c = sorted((j for j in range(n) if j != i and src[i][j] == cls), key=lambda j: -S[i, j])[:1]
                edges |= {(min(i, j), max(i, j)) for j in c}
        fig_data[xyp] = (nodes, S, src, X, sorted(edges), stress)
        with open(RES / f"similarity_{xyp}_nodes.tsv", "w") as fh:
            fh.write("id\tlabel\tspecies\tniche\ttier\tmodel\tsimilarity_to_xyp\tpfam\n")
            for k, nd in enumerate(nodes):
                fh.write(f"{nd['id']}\t{nd['label']}\t{nd['species']}\t{nd['niche']}\t{nd['tier']}\t{nd['model']}\t{'' if k == 0 else format(S[0, k], '.3f')}\t{','.join(sorted(npf.get(nd['id'], [])))}\n")
                if k:
                    niche_rows.append((xyp, nd["species"], nd["niche"], nd["tier"], S[0, k]))
        with open(RES / f"similarity_{xyp}_pairs.tsv", "w") as fh:  # every node pair with its evidence class (not only the drawn edges)
            fh.write("a\tb\tsimilarity\tsource\n")
            for i in range(n):
                for j in range(i + 1, n):
                    fh.write(f"{nodes[i]['label']}\t{nodes[j]['label']}\t{S[i, j]:.3f}\t{src[i][j]}\n")
        with open(RES / f"similarity_{xyp}_edges.tsv", "w") as fh:
            fh.write("a\tb\tsimilarity\tsource\n")
            for i, j in sorted(edges):
                fh.write(f"{nodes[i]['label']}\t{nodes[j]['label']}\t{S[i, j]:.3f}\t{src[i][j]}\n")
        tiers = defaultdict(int)
        for nd in nodes[1:]:
            tiers[nd["tier"]] += 1
        print(f"{xyp}: {n - 1} species {dict(tiers)}; {sum(1 for nd in nodes if nd['has_model'])}/{n} with structure; stress {stress:.2f}; pairs by evidence " + str({h: sum(1 for i in range(n) for j in range(i + 1, n) if src[i][j] == h) for h in ("seq", "dom", "tm")}))

    with open(RES / "similarity_by_niche.tsv", "w") as fh:
        fh.write("xyp\tniche\tn_species\tmedian_similarity\tmax_similarity\n")
        for xyp in XYP_MODEL:
            g = defaultdict(list)
            for r in niche_rows:
                if r[0] == xyp:
                    g[r[2]].append(r[4])
            for nich, v in sorted(g.items()):
                fh.write(f"{xyp}\t{NICHE_EN.get(nich, nich)}\t{len(v)}\t{np.median(v):.3f}\t{max(v):.3f}\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    # one common axis span for every panel, so that a single scale bar is valid for all of them
    span = max(max(np.ptp(d[3][:, 0]), np.ptp(d[3][:, 1])) for d in fig_data.values()) * 1.12

    def frame(ax, X):
        cx, cy = (X[:, 0].min() + X[:, 0].max()) / 2, (X[:, 1].min() + X[:, 1].max()) / 2
        ax.set_xlim(cx - span / 2, cx + span / 2)
        ax.set_ylim(cy - span / 2, cy + span / 2)
        ax.set_aspect("equal")
        ax.axis("off")

    def draw(ax, xyp):
        nodes, S, src, X, edges, stress = fig_data[xyp]
        for i, j in edges:
            how = src[i][j]
            kw = dict(color="#1a1a1a", ls="-") if how == "seq" else dict(color="#9cbad6", ls="-") if how == "tm" else dict(color="#555555", ls=(0, (4, 3)))
            ax.plot([X[i, 0], X[j, 0]], [X[i, 1], X[j, 1]], lw=0.4 + 2.0 * S[i, j], alpha=0.35 + 0.5 * S[i, j], zorder=1, **kw)
        for k, nd in enumerate(nodes):
            big = k == 0
            ax.scatter(X[k, 0], X[k, 1], s=900 if big else 260, marker="o", zorder=2,
                       color="#ffee00" if big else PALETTE.get(nd["niche"], "#cccccc"),
                       edgecolor="black", linewidth=1.2 if big else 0.8)
            ax.text(X[k, 0], X[k, 1], nd["label"], ha="center", va="center", fontsize=9 if big else 5.2, zorder=3)
        ax.set_title(f"{xyp}   (stress {stress:.2f})", fontsize=10)
        frame(ax, X)

    def scale_bar(fig, ax, leg):
        """Scale bar under the legend box. Length = 0.2 similarity in the units of the (common) axis span."""
        fig.canvas.draw()
        wpx = ax.get_window_extent().width
        lb = leg.get_window_extent()
        inv = fig.transFigure.inverted()
        (x0, y0), (x1, y1) = inv.transform((lb.x0, lb.y0)), inv.transform((lb.x0 + 0.2 / span * wpx, lb.y0))
        yb = y0 - 0.012
        fig.add_artist(Line2D([x0, x1], [yb, yb], transform=fig.transFigure, color="black", lw=2))
        fig.text(x1 + 0.008, yb, "scale bar = 0.2 difference in similarity (edge length = 1 - similarity)", ha="left", va="center", fontsize=6.5)

    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=NICHE_EN.get(k, k)) for k, c in PALETTE.items()]
    handles += [Line2D([0], [0], color="#1a1a1a", lw=1.8, label="sequence (BLASTP / profile)"),
                Line2D([0], [0], color="#555555", lw=1.2, ls=(0, (4, 3)), label="shared Pfam domain"),
                Line2D([0], [0], color="#9cbad6", lw=1.8, label="structure only (TM-score >= 0.5)")]
    for xyp in fig_data:
        fig, ax = plt.subplots(figsize=(7, 7))
        draw(ax, xyp)
        leg = fig.legend(handles=handles, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, 0.02), frameon=False, ncol=3)
        scale_bar(fig, ax, leg)
        fig.savefig(RES / f"similarity_{xyp}.png", dpi=300, bbox_inches="tight")
        fig.savefig(RES / f"similarity_{xyp}.svg", bbox_inches="tight")
        plt.close(fig)
    x1 = None   # Xyp1 two-node singleton, filled below and drawn in the combined A4 figure

    # Xyp1: no AlphaFold model, no hit outside Xylella except the sister species X. taiwanensis -> two-node singleton
    s1 = [r for r in csv.DictReader(open(RES / "profile_hits.tsv"), delimiter="\t") if r["xyp"] == "Xyp1" and role_of.get(sp_of.get(r["target"].split("|")[0]), "").startswith("sister")]
    if s1:
        tid = s1[0]["target"]
        sp = sp_of[tid.split("|")[0]]
        f1 = RES / "sim_pool_Xyp1.faa"
        f1.write_text(f">Xyp1\n{queries['Xyp1']}\n>{tid}\n{proteome[tid]}\n")
        w1, ok1 = blast_pairs(a.blast_bin, f1, "poolx_Xyp1")
        b1 = w1.get(tuple(sorted(("Xyp1", tid))), 0.0)
        S1 = max(b1, FLOOR["seq"])
        fig, ax = plt.subplots(figsize=(7, 3.6))
        X1 = np.array([[0.0, 0.0], [1 - S1, 0.0]])
        ax.plot(X1[:, 0], X1[:, 1], color="#1a1a1a", lw=0.4 + 2.0 * S1, alpha=0.35 + 0.5 * S1, zorder=1)
        ax.scatter(*X1[0], s=900, color="#ffee00", edgecolor="black", linewidth=1.2, zorder=2)
        ax.text(*X1[0], "Xyp1", ha="center", va="center", fontsize=9, zorder=3)
        ax.scatter(*X1[1], s=260, color=PALETTE.get(niche_of[sp], "#cccccc"), edgecolor="black", linewidth=0.8, zorder=2)
        ax.text(*X1[1], code(sp), ha="center", va="center", fontsize=5.2, zorder=3)
        ax.set_title("Xyp1   singleton: its only homolog in the panel is in the sister species", fontsize=10)
        frame(ax, X1)
        ax.text(0.5, 0.0, f"BLASTP identity {s1[0] and ''}{float(next(r for r in blast_rows if r['xyp'] == 'Xyp1' and r['species'] == sp)['pident']):.1f} %, coverage 100 %, similarity {b1:.2f}\n"
                f"none of the other {len({r['species'] for r in blast_rows if not r['role'].startswith(('positive', 'sister'))})} species has a hit (BLASTP, jackhmmer); no structure model",
                transform=ax.transAxes, ha="center", fontsize=7)
        leg = fig.legend(handles=handles, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, 0.02), frameon=False, ncol=3)
        scale_bar(fig, ax, leg)
        fig.savefig(RES / "similarity_Xyp1.png", dpi=300, bbox_inches="tight")
        fig.savefig(RES / "similarity_Xyp1.svg", bbox_inches="tight")
        plt.close(fig)
        print(f"Xyp1: singleton with {sp} {tid}, similarity {b1:.3f}")
        x1 = dict(X=X1, S=S1, sp=sp, niche=niche_of[sp],
                  pident=float(next(r for r in blast_rows if r['xyp'] == 'Xyp1' and r['species'] == sp)['pident']),
                  n_other=len({r['species'] for r in blast_rows if not r['role'].startswith(('positive', 'sister'))}))

    # ---------------- combined figure: one A4-height page (7.0 x 9.7 in, the MPMI two-column maximum), Xyp1 to Xyp5 ----------------
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    fig = plt.figure(figsize=(7.0, 9.7))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.62, 1, 1], left=0.008, right=0.992, top=0.992, bottom=0.008, wspace=0.02, hspace=0.035)

    LETTERS = False      # panel letters and Xyp titles are NOT drawn: letters are added when the composite is assembled; the query node carries its name

    def draw_page(ax, xyp, letter):
        nodes, S, src, X, edges, stress = fig_data[xyp]
        for i, j in edges:
            how = src[i][j]
            kw = dict(color="#1a1a1a", ls="-") if how == "seq" else dict(color="#9cbad6", ls="-") if how == "tm" else dict(color="#555555", ls=(0, (3, 2.5)))
            ax.plot([X[i, 0], X[j, 0]], [X[i, 1], X[j, 1]], lw=0.3 + 1.5 * S[i, j], alpha=0.35 + 0.5 * S[i, j], zorder=1, **kw)
        for k, nd in enumerate(nodes):
            big = k == 0
            ax.scatter(X[k, 0], X[k, 1], s=820 if big else 285, marker="o", zorder=2,
                       color="#ffee00" if big else PALETTE.get(nd["niche"], "#cccccc"), edgecolor="black", linewidth=1.0 if big else 0.6)
            ax.text(X[k, 0], X[k, 1], nd["label"], ha="center", va="center", fontsize=8 if big else 6, fontweight="bold" if big else "normal", zorder=3)
        frame(ax, X)
        if LETTERS:
            ax.text(0.0, 1.0, letter, transform=ax.transAxes, fontsize=22, va="top", ha="left")
        print(f"  panel {letter} {xyp}: stress {stress:.2f}")

    page_axes = {}
    if x1 is not None:
        ax = fig.add_subplot(gs[0, 0])
        X1, S1 = x1["X"], x1["S"]
        ax.plot(X1[:, 0], X1[:, 1], color="#1a1a1a", lw=0.3 + 1.5 * S1, alpha=0.35 + 0.5 * S1, zorder=1)
        ax.scatter(*X1[0], s=820, color="#ffee00", edgecolor="black", linewidth=1.0, zorder=2)
        ax.text(*X1[0], "Xyp1", ha="center", va="center", fontsize=8, fontweight="bold", zorder=3)
        ax.scatter(*X1[1], s=285, color=PALETTE.get(x1["niche"], "#cccccc"), edgecolor="black", linewidth=0.6, zorder=2)
        ax.text(*X1[1], code(x1["sp"]), ha="center", va="center", fontsize=6, zorder=3)
        cx = X1[:, 0].mean()
        ax.set_xlim(cx - span / 2, cx + span / 2)
        ax.set_ylim(-span * 0.32, span * 0.32)           # same data units per inch as the other panels (panel is 0.62 as tall)
        ax.set_aspect("equal"); ax.axis("off")
        if LETTERS:
            ax.text(0.0, 1.0, "A", transform=ax.transAxes, fontsize=22, va="top", ha="left")
    for (r, c), xyp, letter in (((1, 0), "Xyp2", "B"), ((1, 1), "Xyp3", "C"), ((2, 0), "Xyp4", "D"), ((2, 1), "Xyp5", "E")):
        ax = fig.add_subplot(gs[r, c])
        draw_page(ax, xyp, letter)
        page_axes[xyp] = ax
    axL = fig.add_subplot(gs[0, 1])
    axL.axis("off")
    leg = axL.legend(handles=handles + [Line2D([0], [0], marker="o", color="w", markerfacecolor="#ffee00", markeredgecolor="black", markersize=11, label="Xyp (query)")],
                     loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=6.6, frameon=False, handlelength=1.6, columnspacing=1.0, labelspacing=0.55)
    fig.canvas.draw()
    wpx = page_axes["Xyp2"].get_window_extent().width
    inv = fig.transFigure.inverted()
    p = axL.get_position()
    (xa, ya), (xb, _) = inv.transform((0, 0)), inv.transform((0.2 / span * wpx, 0))
    xs, ys = p.x0 + 0.045, p.y0 + 0.055
    fig.add_artist(Line2D([xs, xs + (xb - xa)], [ys, ys], transform=fig.transFigure, color="black", lw=2))
    fig.text(xs + (xb - xa) + 0.01, ys, "0.2 difference in similarity (edge length = 1 − similarity)", ha="left", va="center", fontsize=6.3)
    fig.savefig(RES / "fig_similarity_networks.png", dpi=300)
    fig.savefig(RES / "fig_similarity_networks.svg")
    # preview with panel letters (Arial, regular, like the other composites) for drafts only; the final file has no letters
    try:
        from PIL import Image, ImageDraw, ImageFont
        im = Image.open(RES / "fig_similarity_networks.png").convert("RGB")
        W_, H_ = im.size
        fnt = ImageFont.truetype("/mnt/c/Windows/Fonts/arial.ttf", int(H_ * 0.032))
        dr = ImageDraw.Draw(im)
        cells = [("A", fig.axes[0]), ("B", page_axes["Xyp2"]), ("C", page_axes["Xyp3"]), ("D", page_axes["Xyp4"]), ("E", page_axes["Xyp5"])]
        for lab, a_ in cells:
            p_ = a_.get_position()
            dr.text((p_.x0 * W_ + 8, (1 - p_.y1) * H_ + 4), lab, font=fnt, fill="black")
        im.save(RES / "fig_similarity_networks_preview_letters.png")
    except Exception as e:
        print("letters preview not written:", type(e).__name__, e)
    plt.close(fig)
    print("figures ->", RES / "fig_similarity_networks.png", "(+ .svg)")

if __name__ == "__main__":
    main()
