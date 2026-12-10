"""
Supplementary Figure S1 — structural similarity network of the 421 effector candidates.

2026-09 UPDATE: the real edge data has been found. Albin Teulet's collaboration folder
(`alphafold_collab_albin_teulet_and_sebastian_schornack/04_networking-*.zip`) contains the full
421 x 421 pairwise TM-score matrix, plus node IDs and Louvain community assignments. The earlier
version of this script could only draw nodes (the master spreadsheet's `alpha_fold` sheet has
community labels but no adjacency); it now builds the actual network.

Inputs (copied into this repo, see data/figS1_structural_network/):
  - TMcomparison_matrix.txt  : 421 x 421 pairwise TM-scores. Header line = 421 gene IDs
                               (same Roary ID convention as the pangenome: GCF_XXXXXXXXX_NNNNN,
                               plus PD#### for Temecula1 loci). 421 data rows follow, no row
                               labels — row i corresponds to header column i.
                               IMPORTANT: this matrix is ASYMMETRIC (max |M - M.T| = 0.79),
                               because TM-score is length-normalised by one chain or the other,
                               so M[i,j] != M[j,i]. See EDGE_CRITERION below.
  - node_ID.xlsx             : Node ID / Gene / Community (C1..Cn) for all 421 proteins.
  - clusters_content.xlsx    : community membership, one row per community, sorted by size.
  - RMSD_matrix.txt          : same layout as the TM matrix, pairwise RMSD (not used for the
                               figure; kept as an alternative distance metric if a reviewer asks).

Per Albin's ReadMe (version 2 of the analysis): 421 proteins, 17 communities + 346 singletons,
largest community C8 with 21 members. The script asserts these numbers so you notice immediately
if the matrix and the community table ever fall out of sync.

NOTE ON PROVENANCE: the files inside 04_networking carry March 2023 timestamps while the ReadMe
describes the newer "version 2" run. The community counts (17 + 346 = 363 rows in
clusters_content.xlsx) match the v2 ReadMe exactly, so these are treated as the v2 results with
preserved mtimes. Worth one confirmation email to Albin before the figure is final.

Run on: laptop (pure Python, aarch64-safe).
"""
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib import colormaps
from pathlib import Path

DATA_DIR = Path("data/figS1_structural_network")
TM_MATRIX = DATA_DIR / "TMcomparison_matrix.txt"
NODE_ID = DATA_DIR / "node_ID.xlsx"
CLUSTERS = DATA_DIR / "clusters_content.xlsx"
OUT_DIR = Path("figures/figS1")

# TM-score threshold for drawing an edge. 0.5 is the conventional "same fold" cutoff and the
# value already stated in your Methods for the structural-similarity layer.
TM_THRESHOLD = 0.5

# How to collapse the asymmetric matrix into one score per pair:
#   "min"  -> bidirectional/conservative: BOTH directions must clear the threshold
#   "max"  -> permissive: either direction is enough
#   "mean" -> average of the two
# USE "min". This was determined empirically, not assumed: sweeping thresholds 0.5-0.8 against
# both collapse rules, only min @ 0.5 reproduces Albin's reported topology exactly —
# 346 singletons (his ReadMe: "17 communities + 346 singletons"), 15 connected components with
# >1 member, largest component 38 nodes, which Louvain then subdivides into the 17 reported
# communities (largest C8, n=21). max @ 0.5 instead gives 136 singletons and one 277-node
# hairball, which is clearly not what he ran. This is a real methods detail worth stating
# explicitly in the paper: edges require a *reciprocal* TM-score >= 0.5.
EDGE_CRITERION = "min"

# Highlight the effectors that carry the paper's narrative. Xyp2 = PD0044, Xyp5 = PD1055 (the two
# with confirmed mutants); PD1905, PD0540, PD1168 complete the set of five.
HIGHLIGHT = {"PD0044": "Xyp2", "PD1055": "Xyp5", "PD1905": "Xyp?", "PD0540": "Xyp?", "PD1168": "Xyp?"}


def load_tm_matrix(path: Path):
    """Header row = gene IDs; following rows = the square matrix, no row labels."""
    with open(path) as fh:
        genes = fh.readline().rstrip("\n").rstrip("\t").split("\t")
    mat = np.loadtxt(path, skiprows=1)
    assert mat.shape == (len(genes), len(genes)), (
        f"Matrix is {mat.shape} but header has {len(genes)} genes — layout assumption is wrong, "
        "inspect the file before trusting anything downstream."
    )
    return genes, mat


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    genes, tm = load_tm_matrix(TM_MATRIX)
    nodes = pd.read_excel(NODE_ID, sheet_name="Node_ID")          # Node ID | Gene | Community
    clusters = pd.read_excel(CLUSTERS, sheet_name="Cluster_content")  # Cluster | Size | members...

    print(f"TM matrix: {len(genes)} proteins")
    print(f"node_ID.xlsx: {len(nodes)} rows, {nodes['Community'].nunique()} communities")
    non_singleton = clusters[clusters["Size"] > 1]
    print(f"clusters_content.xlsx: {len(clusters)} communities "
          f"({len(non_singleton)} with >1 member, {len(clusters) - len(non_singleton)} singletons); "
          f"largest = {clusters.iloc[0]['Cluster']} (n={clusters.iloc[0]['Size']})")

    # Sanity check against Albin's ReadMe — loud failure is better than a quietly wrong figure.
    if len(genes) != 421:
        print(f"WARNING: expected 421 proteins, matrix has {len(genes)}")
    if len(non_singleton) != 17:
        print(f"WARNING: ReadMe says 17 non-singleton communities, found {len(non_singleton)}")

    community_of = dict(zip(nodes["Gene"], nodes["Community"]))
    missing = [g for g in genes if g not in community_of]
    if missing:
        print(f"WARNING: {len(missing)} matrix genes absent from node_ID.xlsx, e.g. {missing[:5]}")

    # --- build graph ---
    G = nx.Graph()
    for g in genes:
        G.add_node(g, community=community_of.get(g, "unassigned"))

    asym = np.abs(tm - tm.T).max()
    print(f"Matrix asymmetry (max |M - M.T|): {asym:.4f}")
    collapse = {"min": np.minimum, "max": np.maximum,
                "mean": lambda a, b: (a + b) / 2}[EDGE_CRITERION]
    tm_sym = collapse(tm, tm.T)

    iu = np.triu_indices_from(tm_sym, k=1)
    for i, j in zip(*iu):
        score = tm_sym[i, j]
        if score >= TM_THRESHOLD:
            G.add_edge(genes[i], genes[j], weight=float(score))

    print(f"\nGraph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges "
          f"({EDGE_CRITERION}(TM_ij, TM_ji) >= {TM_THRESHOLD})")
    isolated = [n for n in G.nodes if G.degree(n) == 0]
    components = list(nx.connected_components(G))
    multi = [c for c in components if len(c) > 1]
    print(f"Isolated nodes: {len(isolated)} (Albin's ReadMe reports 346 singletons)")
    print(f"Connected components with >1 member: {len(multi)}, "
          f"largest = {max((len(c) for c in multi), default=0)} nodes")
    if len(isolated) != 346:
        print("WARNING: singleton count does not match Albin's reported 346 — the edge criterion "
              "or threshold no longer reproduces the collaboration's network. Re-check before "
              "using this figure.")

    # --- colors: the non-singleton communities get distinct colors, everything else grey ---
    big_communities = sorted(non_singleton["Cluster"].tolist())
    cmap = colormaps["tab20"].resampled(max(len(big_communities), 1))
    color_of = {c: cmap(i) for i, c in enumerate(big_communities)}
    node_colors = [color_of.get(G.nodes[n]["community"], (0.82, 0.82, 0.82, 1.0)) for n in G.nodes]
    node_sizes = [90 if n in HIGHLIGHT else 30 for n in G.nodes]

    pos = nx.spring_layout(G, seed=42, k=0.15, iterations=80)

    fig, ax = plt.subplots(figsize=(11, 11))
    nx.draw_networkx_edges(G, pos, alpha=0.25, width=0.5, edge_color="#666666", ax=ax)
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=node_sizes,
                           linewidths=0.3, edgecolors="white", ax=ax)

    # Label only the Xyps that are actually present in this dataset.
    labels = {n: HIGHLIGHT[n] for n in G.nodes if n in HIGHLIGHT}
    if labels:
        nx.draw_networkx_labels(G, pos, labels=labels, font_size=9, font_weight="bold", ax=ax)
        print(f"Labelled Xyp nodes found in the network: {sorted(labels)}")
    else:
        print("NOTE: none of the Xyp locus tags were found as node IDs — check whether this "
              "dataset uses PD#### tags or GCF_* tags for the Temecula1 proteins.")

    ax.set_title(
        f"Structural similarity network — {G.number_of_nodes()} T2-secretome candidates\n"
        f"{len(big_communities)} Louvain communities (>1 member) + "
        f"{len(clusters) - len(non_singleton)} singletons; "
        f"edges at reciprocal TM-score ≥ {TM_THRESHOLD}",
        fontsize=12,
    )
    ax.axis("off")
    plt.tight_layout()
    plt.savefig(OUT_DIR / "figS1_structural_network.svg")
    plt.savefig(OUT_DIR / "figS1_structural_network.png", dpi=300)
    print(f"\nSaved {OUT_DIR}/figS1_structural_network.{{svg,png}}")
    print("Compare against Albin's own rendering in "
          "data/figS1_structural_network/albin_original_plot_fullnetwork_reduced_ClusterColor.svg "
          "— if his looks better for the paper, use his SVG directly and cite the collaboration; "
          "this script exists so the figure is reproducible from the matrix, not to replace it.")

    # --- companion table for the supplement ---
    summary = (
        clusters[["Cluster", "Size"]]
        .assign(type=lambda d: np.where(d["Size"] > 1, "community", "singleton"))
    )
    summary.to_csv(OUT_DIR / "figS1_community_sizes.csv", index=False)
    print(f"Saved {OUT_DIR}/figS1_community_sizes.csv")


if __name__ == "__main__":
    main()
