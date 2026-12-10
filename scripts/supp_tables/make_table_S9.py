#!/usr/bin/env python3
"""Supplementary Table S9 - structural communities and reciprocal TM-scores (Fig. 2).

Recomputed from the collaboration's 421 x 421 US-align matrix, not copied from a figure:

  TableS9a_structural_nodes.tsv       one row per candidate: Louvain community, community
                                      size, degree at reciprocal TM >= 0.5, best partner and
                                      its reciprocal TM-score (the Fig. 2B ranking)
  TableS9b_community_summary.tsv      one row per Louvain community, with members
  TableS9_README.txt                  what the matrix is, the edge rule, and the checks

The matrix is ASYMMETRIC (TM-score is length-normalised by one chain or the other), so a
pair is scored by min(TM_ij, TM_ji): an edge requires BOTH directions to clear 0.5. That rule
is the one that reproduces the collaboration's topology (346 singletons, 17 communities,
largest 21) - see scripts/figS1_structural_clusters/01_plot_network.py for the threshold sweep
that established it.

Data S1 of the supplement is the matrix itself
(data/figS1_structural_network/TMcomparison_matrix.txt); this table is its summary.

Run from the project root (paper_pan_effectome):
    python xf-effectome-pangenome/scripts/supp_tables/make_table_S9.py
"""
import csv
import sys
from pathlib import Path

import numpy as np
import openpyxl

ROOT = Path(__file__).resolve().parents[3]
REPO = ROOT / "xf-effectome-pangenome"
DATA = REPO / "data" / "figS1_structural_network"
OUT = REPO / "supplementary_tables"
TM_THRESHOLD = 0.5

# locus tag -> name used in the paper. PD1905 = Xyp3, PD1168 = Xyp4 (see Table S2).
XYP_NAME = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3",
            "PD1168": "Xyp4", "PD1055": "Xyp5"}


def load_matrix(path):
    with open(path) as fh:
        genes = fh.readline().rstrip("\n").rstrip("\t").split("\t")
    mat = np.loadtxt(path, skiprows=1)
    if mat.shape != (len(genes), len(genes)):
        sys.exit(f"matrix is {mat.shape} but the header lists {len(genes)} genes")
    return genes, mat


def load_sheet(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    it = ws.iter_rows(values_only=True)
    head = [str(h) if h is not None else "" for h in next(it)]
    rows = [list(r) for r in it if any(v is not None for v in r)]
    wb.close()
    return head, rows


def main():
    genes, tm = load_matrix(DATA / "TMcomparison_matrix.txt")
    _, node_rows = load_sheet(DATA / "node_ID.xlsx", "Node_ID")      # Node ID | Gene | Community
    _, clus_rows = load_sheet(DATA / "clusters_content.xlsx", "Cluster_content")  # Cluster | Size | members

    community_of = {str(r[1]): str(r[2]) for r in node_rows}
    size_of = {str(r[0]): int(r[1]) for r in clus_rows}
    members_of = {str(r[0]): [str(v) for v in r[2:] if v not in (None, "")] for r in clus_rows}

    recip = np.minimum(tm, tm.T)
    np.fill_diagonal(recip, -1.0)
    asym = float(np.abs(tm - tm.T).max())

    best_idx = recip.argmax(axis=1)
    best_tm = recip[np.arange(len(genes)), best_idx]
    degree = (recip >= TM_THRESHOLD).sum(axis=1)

    order = np.argsort(-best_tm)                  # the Fig. 2B ranking
    rank_of = {int(i): r + 1 for r, i in enumerate(order)}

    rows = []
    for i, g in enumerate(genes):
        comm = community_of.get(g, "unassigned")
        rows.append([
            g, XYP_NAME.get(g, ""), comm, size_of.get(comm, ""),
            "singleton" if size_of.get(comm, 1) == 1 else "community",
            int(degree[i]), genes[int(best_idx[i])], f"{best_tm[i]:.3f}",
            "yes" if best_tm[i] >= TM_THRESHOLD else "no", rank_of[i],
        ])
    rows.sort(key=lambda r: r[9])

    with open(OUT / "TableS9a_structural_nodes.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene_id", "xyp_name", "louvain_community", "community_size",
                    "community_type", "degree_at_reciprocal_TM_0.5", "closest_candidate",
                    "best_reciprocal_TM", "above_fold_threshold", "rank_in_Fig2B"])
        w.writerows(rows)

    comm_rows = []
    for c, size in sorted(size_of.items(), key=lambda kv: (-kv[1], kv[0])):
        mem = members_of.get(c, [])
        named = [XYP_NAME[m] for m in mem if m in XYP_NAME]
        comm_rows.append([c, size, "singleton" if size == 1 else "community",
                          ", ".join(named), "; ".join(mem)])
    with open(OUT / "TableS9b_community_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["louvain_community", "size", "type", "named_Xyps", "members"])
        w.writerows(comm_rows)

    n_single = sum(1 for s in size_of.values() if s == 1)
    n_comm = sum(1 for s in size_of.values() if s > 1)
    in_comm = sum(s for s in size_of.values() if s > 1)
    largest = max(size_of.values())
    below = int((best_tm < TM_THRESHOLD).sum())
    isolated = int((degree == 0).sum())
    sizes = sorted((s for s in size_of.values() if s > 1))

    checks = [
        ("proteins in the matrix", len(genes), 421),
        ("singleton communities", n_single, 346),
        ("communities with >1 member", n_comm, 17),
        ("candidates inside those communities", in_comm, 75),
        ("largest community", largest, 21),
        ("candidates with best reciprocal TM < 0.5", below, 346),
        ("nodes with degree 0 at reciprocal TM >= 0.5", isolated, 346),
    ]
    print(f"matrix asymmetry max|M - M.T| = {asym:.4f}; edge rule min(TM_ij, TM_ji) >= {TM_THRESHOLD}")
    bad = False
    for label, got, want in checks:
        ok = got == want
        bad |= not ok
        print(f"  {label:48s} {got:5d}   (expected {want}) {'ok' if ok else '<-- MISMATCH'}")
    print(f"  community sizes (>1): {sizes}")
    for r in rows:
        if r[1]:
            print(f"  {r[1]} ({r[0]}): community {r[2]}, best reciprocal TM {r[7]} to {r[6]}, "
                  f"degree {r[5]}")

    (OUT / "TableS9_README.txt").write_text(
        "Supplementary Table S9 - structural communities and reciprocal TM-scores (Figure 2)\n"
        "=================================================================================\n\n"
        "Source: 421 x 421 all-against-all US-align comparison of the predicted models of the\n"
        "421 Xyps, produced in collaboration with A. Teulet and S. Schornack with the pipeline\n"
        "described in Teulet and Schornack (bioRxiv 2026, doi:10.64898/2026.07.12.738046).\n"
        "The matrix itself is Data S1 (TMcomparison_matrix.txt).\n\n"
        f"The matrix is asymmetric (max|M - M.T| = {asym:.4f}) because the TM-score is normalised\n"
        "by the length of one chain or the other. Each pair is therefore scored by\n"
        "min(TM_ij, TM_ji), i.e. an edge requires a RECIPROCAL TM-score of at least 0.5. The\n"
        "permissive rule max(TM_ij, TM_ji) gives a single 277-node component and 136 singletons,\n"
        "which does not reproduce the reported topology.\n\n"
        "TableS9a_structural_nodes.tsv - one row per candidate, ordered as in Figure 2B:\n"
        "  gene_id                       Roary identifier (GCF_* ) or Temecula1 locus tag (PD####)\n"
        "  xyp_name                      Xyp1-Xyp5 where applicable\n"
        "  louvain_community             community label from the collaboration's Louvain run\n"
        "  community_size, community_type\n"
        "  degree_at_reciprocal_TM_0.5   number of partners at the edge rule above\n"
        "  closest_candidate             best partner among the other 420 candidates\n"
        "  best_reciprocal_TM            min(TM_ij, TM_ji) for that pair; the Figure 2B value\n"
        "  above_fold_threshold          whether that score reaches 0.5\n"
        "  rank_in_Fig2B                 1 = highest best reciprocal TM-score\n\n"
        "TableS9b_community_summary.tsv - one row per Louvain community, with its members.\n\n"
        "Checks reproduced by scripts/supp_tables/make_table_S9.py:\n"
        + "".join(f"  {label}: {got} (expected {want})\n" for label, got, want in checks)
        + "\nCaveat: these values come from the original ParaFold/AlphaFold2 models. The\n"
        "candidates whose input sequence was corrected to the deposited Temecula1 annotation\n"
        "(Table S2, column seq_source) will need re-prediction before the final version, and\n"
        "the counts above may change for those entries.\n",
        encoding="utf-8",
    )
    print("\nwrote TableS9a_structural_nodes.tsv, TableS9b_community_summary.tsv, TableS9_README.txt")
    if bad:
        print("WARNING: at least one check does not match the reported topology - resolve before use.")


if __name__ == "__main__":
    main()
