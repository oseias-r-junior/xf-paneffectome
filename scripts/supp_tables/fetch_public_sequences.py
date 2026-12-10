#!/usr/bin/env python3
"""Compare, for the candidates listed in supplementary_tables/CHECK_length_mismatch_candidates.tsv, the two lengths recorded in S2
(candidate FASTA vs 'unified' sequence) with the DEPOSITED NCBI annotation of Xylella fastidiosa Temecula1 (GCF_000007245.1).
RefSeq re-tagged the genes (PD_RS...); the original PD_0540-style tag is kept as old_locus_tag in the GFF. Standard library only; needs internet.

Outputs (supplementary_tables/):
    public_vs_s2_lengths.tsv      Xyp, PD, S2 lengths, NCBI protein accession, deposited length, which S2 length agrees
    public_temecula1_48.faa       the deposited sequences (use them to re-run the predictors)
"""
import csv
import gzip
import re
import urllib.request
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parents[2] / "supplementary_tables"
BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/007/245/GCF_000007245.1_ASM724v1/GCF_000007245.1_ASM724v1_"


def fetch(suffix):
    req = urllib.request.Request(BASE + suffix, headers={"User-Agent": "seq-check/1.0"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return gzip.decompress(r.read()).decode()


def attr(s, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", s)
    return m.group(1) if m else ""


rs2old, rs2prot = {}, {}
for line in fetch("genomic.gff.gz").splitlines():
    if line.startswith("#"):
        continue
    c = line.split("\t")
    if len(c) < 9:
        continue
    if c[2] == "gene":
        old = attr(c[8], "old_locus_tag")
        if old:
            rs2old[attr(c[8], "locus_tag")] = old.split("%2C")[0].replace("_", "")      # GFF writes 'PD0540%2CPD0540'
    elif c[2] == "CDS":
        rs2prot[attr(c[8], "locus_tag")] = attr(c[8], "protein_id")
old2prot = {rs2old[k]: v for k, v in rs2prot.items() if k in rs2old and v}
seqs, name = {}, None
for line in fetch("protein.faa.gz").splitlines():
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = []
    elif name:
        seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
print("genes with old tag:", len(rs2old), "| PD tags with a protein:", len(old2prot), "| proteins:", len(seqs))

rows = list(csv.DictReader(open(D / "CHECK_length_mismatch_candidates.tsv", encoding="utf-8"), delimiter="\t"))
out, fa = [], []
for r in rows:
    prot = old2prot.get(r["PD"])
    s = seqs.get(prot, "") if prot else ""
    a, u = int(r["length_candidate_fasta"]), int(r["length_unified_sequence"])
    pub = len(s) if s else ""
    if s:
        fa.append(f">{r['Xyp_name']}|{r['PD']}|{prot}\n{s}")
    agree = "none" if not s else ("both" if a == u == pub else "fasta" if pub == a else "unified" if pub == u else "neither")
    out.append([r["Xyp_name"], r["PD"], a, u, prot or "", pub, agree])
with open(D / "public_vs_s2_lengths.tsv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Xyp", "PD", "len_candidate_fasta", "len_unified", "ncbi_protein", "len_deposited_temecula1", "deposited_agrees_with"])
    w.writerows(out)
(D / "public_temecula1_48.faa").write_text("\n".join(fa) + "\n", encoding="utf-8")
print(Counter(o[6] for o in out))
for o in out:
    if o[0] in ("Xyp1", "Xyp4", "Xyp5"):
        print(o)
print("neither:", [(o[0], "fasta", o[2], "unified", o[3], "deposited", o[5]) for o in out if o[6] == "neither"])
