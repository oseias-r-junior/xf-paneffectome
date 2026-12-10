"""
Figure 2 -- structural similarity among the 421 Xyp candidates (panels A and B from ONE data source).

Input: Albin Teulet's 421 x 421 TM-score matrix + his Louvain communities (node_ID.xlsx), as in 01_plot_network.py.
  edge   = reciprocal TM-score  min(TM_ij, TM_ji) >= 0.5   (reproduces his 346 singletons / 17 communities)
  A      = network. Layout = spring layout; everything outside the largest component is then pulled toward the core
           (RADIAL_COMPRESS) so the ring of singletons / small components is tighter and nodes + fonts can be larger.
           Distances in a spring layout carry no quantitative meaning, so this changes nothing but the use of space.
  B      = best reciprocal TM-score of each candidate to any other candidate, ranked.  max_j min(TM_ij, TM_ji).
Named Xyps (same mark in both panels): Xyp1 PD0540, Xyp2 PD0044, Xyp3 PD1905, Xyp4 PD1168, Xyp5 PD1055.
All 421 candidates are Xyps; the named five are only highlighted.

Run from the repo root (needs pandas/openpyxl -> WSL):  python3 scripts/figS1_structural_clusters/02_fig2_panels.py
"""
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colormaps
from pathlib import Path

DATA = Path("data/figS1_structural_network")
OUT = Path("figures/fig2_structure")
OUT.mkdir(parents=True, exist_ok=True)

TM_THRESHOLD = 0.5
RADIAL_COMPRESS = 0.5           # < 1 pulls the outer ring toward the core
CORE_EXPAND = 1.5               # > 1 spreads the 38-node core so its nodes overlap less
NAMED = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3", "PD1168": "Xyp4", "PD1055": "Xyp5"}
MARK = "#C0392B"                # ring colour of the named Xyps, identical in A and B
GREY = (0.80, 0.80, 0.80, 1.0)
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})

with open(DATA / "TMcomparison_matrix.txt") as fh:
    genes = fh.readline().rstrip("\n").rstrip("\t").split("\t")
tm = np.loadtxt(DATA / "TMcomparison_matrix.txt", skiprows=1)
assert tm.shape == (421, 421) and len(genes) == 421
nodes = pd.read_excel(DATA / "node_ID.xlsx", sheet_name="Node_ID")
clusters = pd.read_excel(DATA / "clusters_content.xlsx", sheet_name="Cluster_content")
community_of = dict(zip(nodes["Gene"], nodes["Community"]))
multi_comm = sorted(clusters.loc[clusters["Size"] > 1, "Cluster"])
assert len(multi_comm) == 17

sym = np.minimum(tm, tm.T)
np.fill_diagonal(sym, 0)
best = sym.max(axis=1)                                   # best reciprocal TM to any other candidate
n_single = int((best < TM_THRESHOLD).sum())
assert n_single == 346, n_single
missing = [p for p in NAMED if p not in genes]
assert not missing, missing

# ---------------- Panel A ----------------
G = nx.Graph()
G.add_nodes_from(genes)
for i, j in zip(*np.triu_indices(421, k=1)):
    if sym[i, j] >= TM_THRESHOLD:
        G.add_edge(genes[i], genes[j])
pos = nx.spring_layout(G, seed=42, k=0.15, iterations=80)
core = max(nx.connected_components(G), key=len)
c = np.mean([pos[n] for n in core], axis=0)
pos = {n: (c + CORE_EXPAND * (np.array(p) - c) if n in core else c + RADIAL_COMPRESS * (np.array(p) - c))
       for n, p in pos.items()}

cmap = colormaps["tab20"].resampled(len(multi_comm))
col = {k: cmap(i) for i, k in enumerate(multi_comm)}
colors = [col.get(community_of.get(n), GREY) for n in G.nodes]
sizes = [150 if n in NAMED else 80 for n in G.nodes]

figA, ax = plt.subplots(figsize=(8, 8))
nx.draw_networkx_edges(G, pos, alpha=0.35, width=0.9, edge_color="#555555", ax=ax)
grey_nodes = [n for n in G.nodes if community_of.get(n) not in col]
comm_nodes = [n for n in G.nodes if community_of.get(n) in col]    # drawn last so no grey node hides a community member
for group in (grey_nodes, comm_nodes):
    nx.draw_networkx_nodes(G, pos, nodelist=group, node_color=[col.get(community_of.get(n), GREY) for n in group],
                           node_size=[150 if n in NAMED else 80 for n in group], linewidths=0.4, edgecolors="white", ax=ax)
named_nodes = [n for n in G.nodes if n in NAMED]
nx.draw_networkx_nodes(G, pos, nodelist=named_nodes, node_color=[col.get(community_of.get(n), GREY) for n in named_nodes],
                       node_size=190, linewidths=2.4, edgecolors=MARK, ax=ax)
for n in named_nodes:
    x, y = pos[n]
    d = (np.array([x, y]) - c)
    d = d / (np.linalg.norm(d) or 1)
    ax.annotate(NAMED[n], (x, y), xytext=tuple(d * 34), textcoords="offset points", ha="center", va="center",
                fontsize=18, fontweight="bold", color=MARK)
ax.set_aspect("equal")
ax.axis("off")
figA.tight_layout()
figA.savefig(OUT / "fig2A_network.svg")
figA.savefig(OUT / "fig2A_network.png", dpi=300)

# ---------------- Panel B ----------------
order = np.argsort(best)
ranked = best[order]
gr = [genes[i] for i in order]
figB, ax = plt.subplots(figsize=(7, 6))
ax.scatter(np.arange(421), ranked, s=22, color="#AEB6C1", linewidths=0, zorder=2)
ax.axhline(TM_THRESHOLD, ls="--", color="k", lw=1.4, zorder=1)
ax.text(8, TM_THRESHOLD + 0.015, "same fold (TM ≥ 0.5)", fontsize=14, va="bottom")
offs = {"Xyp4": (-5, -42), "Xyp1": (42, -40), "Xyp2": (-25, 40), "Xyp5": (48, -40), "Xyp3": (-55, 34)}
pts = {}
for p, name in NAMED.items():
    r = gr.index(p)
    pts[name] = (r, ranked[r])
    ax.scatter([r], [ranked[r]], s=95, facecolor="#AEB6C1", edgecolor=MARK, linewidths=2.2, zorder=4)
    ax.annotate(name, (r, ranked[r]), xytext=offs[name], textcoords="offset points", ha="center", va="center",
                fontsize=15, fontweight="bold", color=MARK,
                arrowprops=dict(arrowstyle="-", color="#777777", lw=1.0, shrinkA=2, shrinkB=5))
ax.set_xlim(-12, 435)
ax.set_ylim(0.1, 1.0)
ax.set_xlabel("421 candidates, ranked", fontsize=15)
ax.set_ylabel("Best reciprocal TM-score\nto any other candidate", fontsize=15)
ax.tick_params(labelsize=13)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.set_title(f"{n_single}/421 have no structural relative", fontsize=16)
figB.tight_layout()
figB.savefig(OUT / "fig2B_rank_curve.svg")
figB.savefig(OUT / "fig2B_rank_curve.png", dpi=300)

# ---------------- preview composite (final composition is done in PowerPoint) ----------------
fig = plt.figure(figsize=(16, 7.2))
for k, (f, lab) in enumerate([(OUT / "fig2A_network.png", "A"), (OUT / "fig2B_rank_curve.png", "B")]):
    a = fig.add_axes([0.0 if k == 0 else 0.52, 0.0, 0.5 if k == 0 else 0.48, 1.0])
    a.imshow(plt.imread(f)); a.axis("off")
    a.text(0.02, 0.97, lab, transform=a.transAxes, fontsize=30, va="top")
fig.savefig(OUT / "fig2_preview.png", dpi=120)

print("named Xyps (rank, best reciprocal TM, community):")
for p, name in NAMED.items():
    print(f"  {name} {p}: rank {pts[name][0]}, TM {pts[name][1]:.3f}, {community_of.get(p)}")
print("best TM >= 0.5:", int((best >= 0.5).sum()), "| singletons:", n_single)
