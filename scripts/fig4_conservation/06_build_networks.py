#!/usr/bin/env python3
"""Ortholog networks for the Xyps, following the logic of the original figure (seminar slide 43) and of the
layered similarity searches of Seong & Krasileva (BLASTP -> HHblits -> HHsearch -> TM-align):

    the EVIDENCE that found a gene decides how it is drawn
        BLASTP   (>= 50 % identity, E <= 1e-10, coverage >= 65 %: the 'strong' call of 03)
                 -> SOLID edge to the Xyp, innermost ring (closest)
        HHblits  (profile search; E <= 1e-10 and coverage >= 65 % of query AND target; species without a
                 BLAST-strong homolog)  -> DASHED edge, second ring
        Pfam     (optional, --use-pfam: domain set Jaccard >= --pfam-min, proteome-wide hmmscan)
                 -> dotted edge, third ring
        TM       (structure only, TM-score >= 0.5, species not covered above; needs --tm-file)
                 -> soft GREY edge, outermost ring (farthest)
    The lower tiers exist to find what the primary-sequence search does not see, so they never re-confirm a
    BLAST hit. One node per species (the one found by the strongest evidence). Nodes are coloured by niche; the
    Xyp is the yellow node. Faint lines between homologs show how similar they are to each other.

Inputs from earlier steps (results/fig4/): conservation_blast.tsv, all_proteomes.faa, xyp_queries.faa (03);
hhblits_hits.tsv (07, job jobs/hhblits_xyps.slurm); optionally pfam_proteomes.domtbl (jobs/pfam_proteomes.slurm)
and a TM table data/conservation/tm_scores.tsv (columns xyp, species, hit_id, tm_score). A missing input leaves
its tier EMPTY with a warning; nothing is invented.

--mcl: cluster the homologs with MCL (inflation 2.0, as in the paper) on the pairwise similarity and draw the
faint homolog-homolog lines only INSIDE clusters. It makes dense networks readable and shows subfamilies; it does
not change which species carry a homolog (that is decided by the tiers above). Needs mcl (env xf_hh).

Run on CCAST (project root, env xf_snake; BLAST+ from xf_prokka):
    python scripts/fig4_conservation/06_build_networks.py [--mcl] [--use-pfam]
Outputs (results/fig4/): network_<Xyp>_nodes.tsv / _edges.tsv, network_<Xyp>.png/.svg, fig_conservation_networks.png
"""
import argparse
import csv
import math
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT_ENV = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin"
DEFAULT_MCL = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_hh/bin/mcl"
FMT = "6 qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore"
PALETTE = {"patogenos_de_plantas": "#3f8f6b", "simbiontes_de_plantas": "#9ad1b0", "endofitos_de_plantas": "#c7e9a8",
           "bacterias_de_solo": "#b08968", "patogenos_humanos": "#e07a7f", "bacterias_de_inseto": "#c9a0dc",
           "UNCATEGORIZED": "#cccccc", "sister_species_control": "#5b8fd9"}
NICHE_EN = {"patogenos_de_plantas": "plant pathogens", "simbiontes_de_plantas": "plant symbionts",
            "endofitos_de_plantas": "plant endophytes", "bacterias_de_solo": "soil bacteria",
            "patogenos_humanos": "human pathogens", "bacterias_de_inseto": "insect-associated bacteria",
            "UNCATEGORIZED": "other / unclassified", "sister_species_control": "sister species (X. taiwanensis)"}
RING = {"blast": 1.0, "hh": 1.8, "pfam": 2.6, "tm": 3.4, "weak": 4.1}
EDGE_STYLE = {"blast": dict(ls="-", color="#1a1a1a", lw=1.5, alpha=0.9),
              "hh": dict(ls=(0, (5, 3)), color="#4d4d4d", lw=1.2, alpha=0.85),
              "pfam": dict(ls=(0, (1, 2)), color="#6a6a6a", lw=1.2, alpha=0.85),
              "tm": dict(ls="-", color="#c4c4c4", lw=1.2, alpha=0.9),
              "weak": dict(ls=":", color="#dddddd", lw=1.0, alpha=0.9)}


def slug(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def code(species):
    parts = species.split()
    return (parts[0][0] + (parts[1][:3] if len(parts) > 1 else "")).lower()


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def union_len(iv):
    iv = sorted((min(a, b), max(a, b)) for a, b in iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if ce is None or s > ce + 1:
            tot += (ce - cs + 1) if ce is not None else 0
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ((ce - cs + 1) if ce is not None else 0)


def read_domains(path):
    d = defaultdict(set)
    if path.exists():
        for line in open(path):
            if not line.startswith("#"):
                f = line.split()
                d[f[3]].add(f[0])
    return d


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a and b) else None


def fr_layout(n, edges, seed=7, iters=300):
    rng = np.random.default_rng(seed)
    pos = rng.random((n, 2))
    k = 1.0 / np.sqrt(max(n, 1))
    t = 0.1
    for _ in range(iters):
        delta = pos[:, None, :] - pos[None, :, :]
        dist = np.maximum(np.linalg.norm(delta, axis=2), 1e-3)
        disp = (delta / dist[:, :, None] * (k * k / dist)[:, :, None]).sum(axis=1)
        for i, j, w in edges:
            d = pos[i] - pos[j]
            dd = max(np.linalg.norm(d), 1e-3)
            f = (dd * dd / k) * (0.3 + w)
            disp[i] -= d / dd * f
            disp[j] += d / dd * f
        length = np.maximum(np.linalg.norm(disp, axis=1), 1e-9)
        pos += disp / length[:, None] * np.minimum(length, t)[:, None]
        t = max(t * 0.98, 0.002)
    return pos


def spread(angles, min_gap, iters=200):
    a = np.array(angles, dtype=float)
    n = len(a)
    if n < 2:
        return a
    order = np.argsort(a)
    a = a[order]
    min_gap = min(min_gap, 2 * np.pi / n * 0.95)
    for _ in range(iters):
        moved = False
        for k in range(n):
            nxt = (k + 1) % n
            gap = (a[nxt] - a[k]) if k < n - 1 else (a[0] + 2 * np.pi - a[k])
            if gap < min_gap:
                push = (min_gap - gap) / 2
                a[k] -= push
                a[nxt] += push
                moved = True
        if not moved:
            break
    out = np.empty(n)
    out[order] = a
    return out


def run_mcl(mcl_bin, ids, edges, nodes, inflation, workdir, tag):
    """MCL on homolog-homolog edges (the query, index 0, is excluded). Returns {node index: cluster id}."""
    abc = workdir / f"mcl_{tag}.abc"
    n_edges = 0
    with open(abc, "w") as fh:
        for i, j, w in edges:
            if i != 0 and j != 0:
                fh.write(f"{ids[i]}\t{ids[j]}\t{w:.4f}\n")
                n_edges += 1
    if n_edges == 0:
        return {}
    out = workdir / f"mcl_{tag}.out"
    p = subprocess.run([mcl_bin, str(abc), "--abc", "-I", str(inflation), "-o", str(out)], capture_output=True, text=True)
    if p.returncode != 0:
        print(f"  (mcl failed: {p.stderr[:200]})")
        return {}
    pos = {ids[k]: k for k in range(len(ids))}
    clusters = {}
    for cid, line in enumerate(open(out), start=1):
        for name in line.rstrip("\n").split("\t"):
            if name in pos:
                clusters[pos[name]] = cid
    return clusters


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(REPO / "results/fig4"))
    ap.add_argument("--xyps", default="Xyp1,Xyp2,Xyp3,Xyp4,Xyp5")
    ap.add_argument("--hh-file", default=None, help="default: <results>/hhblits_hits.tsv")
    ap.add_argument("--use-pfam", action="store_true")
    ap.add_argument("--pfam-min", type=float, default=0.5)
    ap.add_argument("--attach", choices=["nearest", "xyp"], default="nearest",
                    help="nearest: nodes of farther layers hang from their most similar earlier-layer node; xyp: all hang from the Xyp")
    ap.add_argument("--faint-min", type=float, default=0.35, help="draw homolog-homolog background edges only above this weight")
    ap.add_argument("--attach-min",type=float, default=0.15, help="minimum pairwise weight to attach to another protein")
    ap.add_argument("--tm-file",default=str(REPO / "data/conservation/tm_scores.tsv"))
    ap.add_argument("--show-weak-only", action="store_true")
    ap.add_argument("--mcl", action="store_true")
    ap.add_argument("--mcl-bin", default=DEFAULT_MCL)
    ap.add_argument("--mcl-inflation", type=float, default=2.0)
    ap.add_argument("--min-weight", type=float, default=0.08)
    ap.add_argument("--blast-bin", default=DEFAULT_ENV)
    a = ap.parse_args()
    res = Path(a.results)

    rows = list(csv.DictReader(open(res / "conservation_blast.tsv"), delimiter="\t"))
    proteome = read_fasta(res / "all_proteomes.faa")
    queries = read_fasta(res / "xyp_queries.faa")
    species_name = {slug(r["species"]): r["species"] for r in rows}
    positive = {r["species"] for r in rows if r["role"] == "positive_control"}
    niche_of = {r["species"]: r["niche"] for r in rows}
    plen = {k: len(v) for k, v in proteome.items()}

    dom_q = read_domains(res / "pfam_xyps.domtbl")
    dom_all = read_domains(res / "pfam_proteomes.domtbl")
    proteome_wide = bool(dom_all)
    if not dom_all:
        dom_hits = read_domains(res / "pfam_hits.domtbl")           # labels BLAST nodes' domains only
        dom_all = {k.split("__", 1)[1]: v for k, v in dom_hits.items() if "__" in k}
    if a.use_pfam and not proteome_wide:
        print("WARNING: --use-pfam but results/fig4/pfam_proteomes.domtbl is missing (sbatch jobs/pfam_proteomes.slurm): Pfam tier empty")

    # profile layer: HHblits table if present, else the jackhmmer stand-in (07b); the legend says which one
    if a.hh_file:
        hh_path = Path(a.hh_file)
    else:
        hh_path = res / "hhblits_hits.tsv" if (res / "hhblits_hits.tsv").exists() else res / "profile_hits.tsv"
    profile_label = "HHblits profile search" if hh_path.name.startswith("hhblits") else "jackhmmer iterative profile search"
    hh_rows = []
    if hh_path.exists():
        hh_rows = [r for r in csv.DictReader(open(hh_path), delimiter="\t") if r["passes_paper_filter"] == "yes"]
        print(f"Profile table {hh_path.name}: {len(hh_rows)} hits pass E <= 1e-10 and coverage >= 65 % both ways")
    else:
        print(f"WARNING: {hh_path} not found (sbatch jobs/jackhmmer_xyps.slurm): the profile tier is EMPTY")
    tm = {}
    if Path(a.tm_file).exists():
        for r in csv.DictReader(open(a.tm_file), delimiter="\t"):
            tm[(r["xyp"], r["species"])] = (float(r["tm_score"]), r.get("hit_id", ""))
        print(f"TM table read: {len(tm)} entries")
    else:
        print(f"(no TM table at {a.tm_file}: the TM tier is empty)")

    fig_data = {}
    for xyp in a.xyps.split(","):
        qdom = dom_q.get(xyp, set())
        nodes = [{"id": xyp, "label": xyp, "species": "query", "niche": "query", "call": "query", "tier": "query",
                  "pident": 100.0, "evalue": None, "tm": None, "seq": queries[xyp], "dom": qdom, "cluster": ""}]
        seen = set()

        def add(sp, pid, tier, call, pident, evalue):
            tmv = tm.get((xyp, sp))
            seen.add(sp)
            nodes.append({"id": pid, "label": code(sp), "species": sp, "niche": niche_of.get(sp, "UNCATEGORIZED"),
                          "call": call, "tier": tier, "pident": pident, "evalue": evalue,
                          "tm": tmv[0] if tmv else None, "seq": proteome.get(pid), "dom": dom_all.get(pid, set()),
                          "cluster": ""})

        # tier 1, sequence
        for r in rows:
            if r["xyp"] == xyp and r["role"] != "positive_control" and r["call"] == "strong" and r["hit"]:
                pid = f"{slug(r['species'])}|{r['hit']}"
                if pid in proteome:
                    add(r["species"], pid, "blast", "strong", float(r["pident"]), float(r["evalue"]))
        # tier 2, HHblits: species with no BLAST-strong homolog, best E-value among hits passing the paper filter
        cand = {}
        for h in hh_rows:
            if h["xyp"] != xyp:
                continue
            sp = species_name.get(h["species"])
            if not sp or sp in seen or sp in positive:
                continue
            ev = float(h["evalue"])
            if sp not in cand or ev < cand[sp][0]:
                cand[sp] = (ev, h["target"], float(h["pident"]))
        for sp, (ev, target, pid_) in cand.items():
            if target in proteome:
                add(sp, target, "hh", "none", pid_, ev)
        # tier 3, Pfam (optional): proteome-wide domain match in species not covered above
        if a.use_pfam and qdom and proteome_wide:
            pc = defaultdict(list)
            best_blast = {(r["xyp"], r["species"]): f"{slug(r['species'])}|{r['hit']}" for r in rows if r["hit"]}
            for pid, dset in dom_all.items():
                jac = jaccard(qdom, dset)
                if jac is None or jac < a.pfam_min or pid not in proteome:
                    continue
                sp = species_name.get(pid.split("|")[0])
                if not sp or sp in seen or sp in positive:
                    continue
                pc[sp].append((-jac, 0 if best_blast.get((xyp, sp)) == pid else 1, abs(plen[pid] - len(queries[xyp])), pid))
            for sp, lst in pc.items():
                add(sp, min(lst)[3], "pfam", "none", 0.0, None)
        # tier 4, structure only
        for (x_, sp), (score, hid) in tm.items():
            if x_ == xyp and sp not in seen and score >= 0.5 and sp in niche_of and sp not in positive:
                add(sp, f"{slug(sp)}|{hid}", "tm", "none", 0.0, None)
        if a.show_weak_only:
            for r in rows:
                if r["xyp"] == xyp and r["call"] == "weak" and r["species"] not in seen and r["role"] != "positive_control" and r["hit"]:
                    pid = f"{slug(r['species'])}|{r['hit']}"
                    if pid in proteome:
                        add(r["species"], pid, "weak", "weak", float(r["pident"]), float(r["evalue"]))

        counts = {t: sum(1 for n in nodes if n["tier"] == t) for t in RING}
        print(f"\n{xyp}: nodes by evidence tier {counts}")
        if len(nodes) < 3:
            print("  no homolog outside the BLAST-excluded Xylella controls: network skipped")
            continue

        tmp = res / f"net_{xyp}.faa"
        with open(tmp, "w") as fh:
            for n in nodes:
                if n["seq"]:
                    fh.write(f">{n['id']}\n{n['seq']}\n")
        for cmd in ([f"{a.blast_bin}/makeblastdb", "-dbtype", "prot", "-in", str(tmp), "-out", str(res / f"net_{xyp}"), "-logfile", "/dev/null"],
                    [f"{a.blast_bin}/blastp", "-query", str(tmp), "-db", str(res / f"net_{xyp}"), "-out", str(res / f"net_{xyp}.tsv"),
                     "-outfmt", FMT, "-evalue", "1e-3", "-max_target_seqs", "500"]):
            p = subprocess.run(cmd, capture_output=True, text=True)
            if p.returncode != 0:
                sys.exit(p.stderr[:400])
        hs = defaultdict(list)
        for line in open(res / f"net_{xyp}.tsv"):
            f = line.rstrip("\n").split("\t")
            if f[0] != f[1]:
                hs[(f[0], f[1])].append((float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[8]), int(f[9])))
        w_blast = {}
        for (q, s), h in hs.items():
            aln = sum(x[1] for x in h)
            idt = sum(x[0] * x[1] for x in h) / aln / 100
            qc = union_len([(x[2], x[3]) for x in h]) / h[0][4]
            sc = union_len([(x[5], x[6]) for x in h]) / h[0][7]
            key = tuple(sorted((q, s)))
            w_blast[key] = max(w_blast.get(key, 0), idt * min(qc, sc))

        edges, edge_rows = [], []
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                wb = w_blast.get(tuple(sorted((nodes[i]["id"], nodes[j]["id"]))))
                wd = jaccard(nodes[i]["dom"], nodes[j]["dom"])
                layers = [x for x in (wb, wd) if x is not None]
                if not layers:
                    continue
                w = sum(layers) / len(layers)
                edge_rows.append((nodes[i]["label"], nodes[j]["label"], nodes[i]["id"], nodes[j]["id"], wb or 0.0,
                                  "" if wd is None else f"{wd:.2f}", w))
                if w >= a.min_weight:
                    edges.append((i, j, w))

        if a.mcl:
            cl = run_mcl(a.mcl_bin, [n["id"] for n in nodes], edges, nodes, a.mcl_inflation, res, xyp)
            for k, cid in cl.items():
                nodes[k]["cluster"] = cid
            kept = [(i, j, w) for i, j, w in edges if i == 0 or j == 0 or (nodes[i]["cluster"] != "" and nodes[i]["cluster"] == nodes[j]["cluster"])]
            print(f"  MCL (I={a.mcl_inflation}): {len(set(cl.values()))} clusters; faint homolog-homolog edges {len(edges)} -> {len(kept)}")
            edges = kept

        # Attachment edge of a node. Nodes found by a more distant layer (profile, Pfam, TM) hang from their most
        # similar node of an EARLIER layer (indirect link through a second protein, as in the original figure) and
        # fall back to the Xyp only when no earlier-layer node is similar enough (w >= --attach-min).
        order = {t: r for r, t in enumerate(sorted(RING, key=RING.get))}
        for k, n in enumerate(nodes):
            n["attach"] = 0
            if k == 0 or a.attach == "xyp" or order[n["tier"]] == 0:
                continue
            cand = [(w, j if i == k else i) for i, j, w in edges
                    if k in (i, j) and 0 not in (i, j) and order[nodes[j if i == k else i]["tier"]] < order[n["tier"]]]
            if cand and max(cand)[0] >= a.attach_min:
                n["attach"] = max(cand)[1]
        n_ind = sum(1 for n in nodes if n["attach"])
        print(f"  indirect attachment: {n_ind} of {sum(1 for n in nodes[1:] if n['tier'] != 'blast')} non-BLAST nodes hang from another protein")

        with open(res / f"network_{xyp}_nodes.tsv", "w") as fh:
            fh.write("id\tlabel\tspecies\tniche\ttier\tblast_call\tpident_to_xyp\thh_evalue\ttm_score\tmcl_cluster\tpfam\tattached_to\n")
            for n in nodes:
                fh.write(f"{n['id']}\t{n['label']}\t{n['species']}\t{n['niche']}\t{n['tier']}\t{n['call']}\t{n['pident']:.1f}\t"
                         f"{'' if n['evalue'] is None else format(n['evalue'], '.1e')}\t{'' if n['tm'] is None else format(n['tm'], '.2f')}\t"
                         f"{n['cluster']}\t{','.join(sorted(n['dom']))}\t{nodes[n['attach']]['label']}\n")
        with open(res / f"network_{xyp}_edges.tsv", "w") as fh:
            fh.write("label_a\tlabel_b\tid_a\tid_b\tw_blast\tw_domain\tw_combined\n")
            for e in edge_rows:
                fh.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in e) + "\n")

        fr = fr_layout(len(nodes), edges)
        ang = np.arctan2(fr[:, 1] - fr[0, 1], fr[:, 0] - fr[0, 0])
        pos = np.zeros((len(nodes), 2))
        for t, radius in RING.items():
            idx = [k for k, n in enumerate(nodes) if n["tier"] == t]
            if idx:
                newang = spread([ang[k] for k in idx], min_gap=2 * math.pi / max(14, len(idx) * 1.4))
                for k, th in zip(idx, newang):
                    pos[k] = [radius * math.cos(th), radius * math.sin(th)]
        fig_data[xyp] = (nodes, edges, pos)
        print(f"  nodes {len(nodes)}, faint homolog-homolog edges drawn: {sum(1 for i, j, w in edges if i and j)} -> network_{xyp}_*.tsv")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        if not fig_data:
            return

        def draw(ax, xyp, nodes, edges, pos):
            for i, j, w in edges:
                if i == 0 or j == 0 or w < a.faint_min:
                    continue
                ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]], color="#888888", lw=0.3 + 1.2 * w,
                        alpha=min(0.06 + 0.35 * w, 0.4), zorder=1)
            for k, n in enumerate(nodes):
                if k:
                    s = n.get("attach", 0)
                    ax.plot([pos[s, 0], pos[k, 0]], [pos[s, 1], pos[k, 1]], zorder=1.5, **EDGE_STYLE[n["tier"]])
            for k, n in enumerate(nodes):
                big = k == 0
                ax.scatter(pos[k, 0], pos[k, 1], s=1100 if big else 330, zorder=2,
                           color="#ffee00" if big else PALETTE.get(n["niche"], "#cccccc"),
                           edgecolor="black" if big else "white", linewidth=1.2 if big else 0.6)
                ax.text(pos[k, 0], pos[k, 1], n["label"], ha="center", va="center", fontsize=9 if big else 5.5, zorder=3)
            ax.set_title(xyp, fontsize=10)
            ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)

        handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=NICHE_EN.get(k, k))
                   for k, c in PALETTE.items()]
        handles += [Line2D([0], [0], color="#1a1a1a", lw=1.5, label="BLASTP (closest)"),
                    Line2D([0], [0], color="#4d4d4d", lw=1.2, ls=(0, (5, 3)), label=profile_label.replace(" iterative", "").replace(" search", "") + " (indirect)"),
                    ]
        # grey edges are TM-align only if the TM tier exists; otherwise they are homolog-homolog similarity
        has_tm = any(n["tier"] == "tm" for nodes, _, _ in fig_data.values() for n in nodes)
        handles.append(Line2D([0], [0], color="#c4c4c4", lw=1.2,
                              label="TM-align (farthest)" if has_tm else "similarity between homologs"))
        if a.use_pfam:
            handles.insert(-1,Line2D([0], [0], color="#6a6a6a", lw=1.2, ls=(0, (1, 2)), label="Pfam domains"))
        for xyp, (nodes, edges, pos) in fig_data.items():
            fig, ax = plt.subplots(figsize=(6.5, 6.5))
            draw(ax, xyp, nodes, edges, pos)
            ax.legend(handles=handles, fontsize=6, frameon=False, loc="lower left")
            fig.tight_layout()
            fig.savefig(res / f"network_{xyp}.png", dpi=300)
            fig.savefig(res / f"network_{xyp}.svg")
            plt.close(fig)
        n = len(fig_data)
        cols = 2 if n > 1 else 1
        fig, axes = plt.subplots((n + 1) // 2, cols, figsize=(6.5 * cols, 6.5 * ((n + 1) // 2)), squeeze=False)
        for ax in axes.ravel():
            ax.axis("off")
        for ax, (xyp, (nodes, edges, pos)) in zip(axes.ravel(), fig_data.items()):
            ax.axis("on")
            draw(ax, xyp, nodes, edges, pos)
        axes.ravel()[0].legend(handles=handles, fontsize=6, frameon=False, loc="lower left")
        fig.tight_layout()
        fig.savefig(res / "fig_conservation_networks.png", dpi=300)
        print(f"\nFigures -> {res}/network_<Xyp>.png and fig_conservation_networks.png")
    except ImportError:
        print("(matplotlib missing: figures skipped)")


if __name__ == "__main__":
    main()
