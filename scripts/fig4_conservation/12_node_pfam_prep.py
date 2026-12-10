#!/usr/bin/env python3
"""FASTA of every protein that is a node in the similarity networks (11_similarity_networks.py), for the full Pfam
annotation (jobs/pfam_nodes.slurm: hmmscan against Pfam-A, GA cut-off). Output: results/fig4/node_proteins.faa.
Run 11 first (it writes similarity_<Xyp>_nodes.tsv); rerun this if the node choice changes."""
import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results/fig4"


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


proteome = read_fasta(RES / "all_proteomes.faa")
queries = read_fasta(RES / "xyp_queries.faa")
ids = set()
for x in ("Xyp2", "Xyp3", "Xyp4", "Xyp5"):
    for r in csv.DictReader(open(RES / f"similarity_{x}_nodes.tsv"), delimiter="\t"):
        ids.add(r["id"])
with open(RES / "node_proteins.faa", "w") as fh:
    for i in sorted(ids):
        seq = proteome.get(i) or queries[i]
        fh.write(f">{i}\n{seq}\n")
print(f"{len(ids)} node proteins -> {RES / 'node_proteins.faa'}")
