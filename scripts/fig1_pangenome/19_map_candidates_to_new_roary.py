#!/usr/bin/env python3
"""Anchor the 421 Xyps (found with the ORIGINAL Roary run) onto the CCAST Roary re-run.

The candidates were selected from the original pan-genome (4,288 proteins); phylogeny, the Tajima's D null and the
conservation percentile come from the CCAST re-run (4,166 families, 1,508 core). This script quantifies how well the two
agree, so the manuscript can say "N of 421 candidates are recovered in the re-run (X% core)" instead of leaving the
two runs unrelated.

Method: each candidate protein (column `aa_seq` of sheet SB_hypothetical in XNP_pipeline.xlsx, deduplicated by gene_name)
is searched with tblastn against roary_out/pan_genome_reference.fa. The best hit is accepted when identity >= --min-id
and the hit covers >= --min-cov of the query. The representative sequence id of the hit is looked up in
clustered_proteins to obtain its re-run cluster, whose number of genomes comes from gene_presence_absence.csv.

Outputs (qc/fig1/): candidates_in_new_roary.tsv (one row per candidate) and a printed summary.
Run on CCAST from the project root (BLAST+, pandas and openpyxl needed); copy XNP_pipeline.xlsx to the cluster first:
    python3 scripts/fig1_pangenome/19_map_candidates_to_new_roary.py \
        --xlsx effector_candidates_main_tables/XNP_pipeline.xlsx --roary-dir roary_out
"""
import argparse
import subprocess
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", default="effector_candidates_main_tables/XNP_pipeline.xlsx")
    ap.add_argument("--roary-dir", default="roary_out")
    ap.add_argument("--out", default="qc/fig1")
    ap.add_argument("--min-id", type=float, default=95.0)
    ap.add_argument("--min-cov", type=float, default=0.90)
    ap.add_argument("--n-genomes", type=int, default=103)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rd = Path(a.roary_dir)

    cand = pd.read_excel(a.xlsx, sheet_name="SB_hypothetical").drop_duplicates("gene_name")
    cand = cand[cand["gene_name"].notna() & cand["aa_seq"].notna()]
    faa = out / "candidates_421.faa"
    with open(faa, "w") as fh:
        for g, s in zip(cand["gene_name"], cand["aa_seq"]):
            fh.write(f">{g}\n{str(s).replace('*', '').strip()}\n")
    print("candidates:", len(cand))

    pgr = rd / "pan_genome_reference.fa"
    db = out / "pgr_db"
    subprocess.run(["makeblastdb", "-dbtype", "nucl", "-in", str(pgr), "-out", str(db), "-logfile", "/dev/null"], check=True)
    hits = out / "candidates_vs_pgr.tsv"
    subprocess.run(["tblastn", "-query", str(faa), "-db", str(db), "-out", str(hits), "-evalue", "1e-10", "-max_target_seqs", "5",
                    "-num_threads", str(a.threads), "-outfmt", "6 qseqid sseqid pident length qlen qstart qend evalue bitscore"], check=True)
    cols = ["q", "s", "pident", "len", "qlen", "qs", "qe", "evalue", "bits"]
    h = pd.read_csv(hits, sep="\t", names=cols)
    h["qcov"] = (h["qe"] - h["qs"] + 1) / h["qlen"]
    best = h.sort_values("bits", ascending=False).drop_duplicates("q")

    id2cluster = {}
    for line in open(rd / "clustered_proteins"):
        name, _, ids = line.partition(":")
        for i in ids.split():
            id2cluster[i] = name.strip()
    gpa = pd.read_csv(rd / "gene_presence_absence.csv", usecols=["Gene", "No. isolates"], low_memory=False).set_index("Gene")["No. isolates"]

    rows = []
    for g in cand["gene_name"]:
        b = best[best["q"] == g]
        if b.empty:
            rows.append(dict(candidate=g, status="no_hit"))
            continue
        b = b.iloc[0]
        rep = str(b["s"]).split()[0]
        cl = id2cluster.get(rep)
        n = int(gpa.get(cl, 0)) if cl is not None else None
        ok = b["pident"] >= a.min_id and b["qcov"] >= a.min_cov
        rows.append(dict(candidate=g, status="recovered" if ok else "weak_hit", representative=rep, cluster=cl, pident=b["pident"],
                         qcov=round(b["qcov"], 3), n_genomes=n,
                         category=None if n is None else "core" if n >= 0.95 * a.n_genomes else "soft_core" if n >= 0.15 * a.n_genomes else "cloud"))
    t = pd.DataFrame(rows)
    t.to_csv(out / "candidates_in_new_roary.tsv", sep="\t", index=False)
    print(t["status"].value_counts().to_string())
    rec = t[t["status"] == "recovered"]
    print("recovered clusters (unique):", rec["cluster"].nunique())
    print(rec["category"].value_counts().to_string())
    print("-> ", out / "candidates_in_new_roary.tsv")


if __name__ == "__main__":
    main()
