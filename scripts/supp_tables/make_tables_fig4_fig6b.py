#!/usr/bin/env python3
"""Supplementary tables built from files already in the project (standard library + numpy only).

  TableS10_conservation_evidence.tsv   Xyp x species x evidence layer (BLASTP, Pfam domain, profile search, Foldseek TM-score)
  TableS12b_biofilm_wells.tsv          crystal-violet absorbance per well (raw, blank value, blank-corrected), all columns of the plate
  TableS12b_biofilm_summary.tsv        mean / SD / n per strain and the one-way ANOVA F for the three strains plotted in Fig. 6B

Run from the project root:
    python3 xf-effectome-pangenome/scripts/supp_tables/make_tables_fig4_fig6b.py
"""
import csv
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]            # .../paper_pan_effectome
FIG4 = ROOT / "xf-effectome-pangenome" / "results" / "fig4"
OUT = ROOT / "xf-effectome-pangenome" / "supplementary_tables"
NB_BIOFILM = ROOT / "jupyter_notebooks" / "biofilm_formation.ipynb"
OUT.mkdir(exist_ok=True)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fig4_table():
    blast = read_tsv(FIG4 / "conservation_blast.tsv")
    dom = {(r["xyp"], r["species"]): r for r in read_tsv(FIG4 / "conservation_domains.tsv")}
    nodes = {}
    for x in (2, 3, 4, 5):
        for r in read_tsv(FIG4 / f"network_Xyp{x}_nodes.tsv"):
            nodes[(f"Xyp{x}", r["species"])] = r
    cols = ["xyp", "pd", "species", "code", "niche", "role", "blastp_call", "pident", "qcov", "scov", "evalue", "blastp_hit",
            "pfam_xyp", "pfam_hit", "pfam_jaccard", "network_tier", "profile_evalue", "foldseek_tm", "mcl_cluster", "pfam_node"]
    n = 0
    with open(OUT / "TableS10_conservation_evidence.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in blast:
            d = dom.get((r["xyp"], r["species"]), {})
            nd = nodes.get((r["xyp"], r["species"]), {})
            w.writerow([r["xyp"], r["pd"], r["species"], nd.get("label", ""), r["niche"], r["role"], r["call"], r["pident"], r["qcov"],
                        r["scov"], r["evalue"], r["hit"], d.get("xyp_domains", ""), d.get("hit_domains", ""), d.get("jaccard", ""),
                        nd.get("tier", ""), nd.get("hh_evalue", ""), nd.get("tm_score", ""), nd.get("mcl_cluster", ""), nd.get("pfam", "")])
            n += 1
    print("fig4 table rows:", n)
    # counts to compare with the text of the manuscript (strong BLASTP hits per Xyp)
    for x in ("Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5", "RpoB_ctrl"):
        strong = [r["species"] for r in blast if r["xyp"] == x and r["call"] == "strong"]
        print(f"  {x}: {len(strong)} strong calls over {sum(1 for r in blast if r['xyp'] == x)} species")
        if x == "Xyp1":
            print("     Xyp1 strong:", strong)


def biofilm_tables():
    nb = json.loads(NB_BIOFILM.read_text(encoding="utf-8"))
    src = None
    for c in nb["cells"]:
        s = "".join(c["source"])
        if c["cell_type"] == "code" and "data_str" in s and "blank_raw" in s:
            src = s
            break
    assert src, "cell with blank_raw/data_str not found"
    blank_txt = re.search(r"blank_raw = '''(.*?)'''", src, re.S).group(1).replace(",", ".").split()
    blank = np.array([float(v) for v in blank_txt])
    blank_avg = blank.mean()
    data_txt = re.search(r'data_str = """(.*?)"""', src, re.S).group(1).strip().splitlines()
    header = data_txt[0].split(",")
    rows = [[float(v) for v in line.split(",")] for line in data_txt[1:]]
    label = {"Xff_WT": "WT", "Xff_0044_1": "dXyp2", "Xff_1055_1": "dXyp5"}
    with open(OUT / "TableS12b_biofilm_wells.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["column_in_notebook", "strain_in_figure", "well", "A590_raw", "blank_mean", "A590_blank_corrected", "plotted_in_fig6B"])
        for j, col in enumerate(header):
            for i, r in enumerate(rows, 1):
                w.writerow([col, label.get(col, ""), i, r[j], f"{blank_avg:.4f}", f"{r[j] - blank_avg:.4f}", "yes" if col in label else "no"])
    groups = {label[c]: np.array([r[header.index(c)] for r in rows]) - blank_avg for c in label}
    with open(OUT / "TableS12b_biofilm_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["strain", "n_wells", "mean_A590_corrected", "sd"])
        for k, v in groups.items():
            w.writerow([k, len(v), f"{v.mean():.4f}", f"{v.std(ddof=1):.4f}"])
    allv = np.concatenate(list(groups.values()))
    ssb = sum(len(v) * (v.mean() - allv.mean()) ** 2 for v in groups.values())
    ssw = sum(((v - v.mean()) ** 2).sum() for v in groups.values())
    f = (ssb / (len(groups) - 1)) / (ssw / (len(allv) - len(groups)))
    print(f"biofilm: {len(blank)} blank wells, mean {blank_avg:.4f}; ANOVA F recomputed = {f:.2f} (manuscript: 7.30)")
    for k, v in groups.items():
        print(f"  {k}: mean {v.mean():.4f} sd {v.std(ddof=1):.4f} n {len(v)}")
    print("  other columns present in the notebook table but NOT plotted:", [c for c in header if c not in label])


if __name__ == "__main__":
    fig4_table()
    biofilm_tables()
