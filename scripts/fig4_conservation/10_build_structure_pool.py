#!/usr/bin/env python3
"""Candidate pool for the structure layer, and the AlphaFold DB models of its proteins.

There are no AlphaFold models for the proteomes of the conservation panel, and the Foldseek AFDB proteome database
holds only 2 of the 36 species, so structure cannot sweep the proteomes blindly. The structure layer therefore works
on a POOL of every protein that ANY sequence-based layer flagged, even weakly:
  - BLASTP hit of 03 (strong or weak),
  - jackhmmer hit of 07b at E <= 1e-3 (whether or not it passed the paper filter),
  - protein carrying a Pfam domain of the Xyp (domain_layer.domtbl, GA cut-off).
Each pool protein is mapped to UniProt by its RefSeq ID and kept ONLY if the UniProt sequence is identical to the
proteome sequence (so the AlphaFold model is the model of this very protein). Models are saved in
data/conservation/af_models/pool/. Output: results/fig4/pool_<Xyp>.tsv (one row per protein, layer flags) and
results/fig4/pool_models.tsv (protein -> UniProt -> model file, or why there is none).
The pool is later aligned all-against-all with Foldseek TM-align (jobs/foldseek_pool.slurm).
"""
import csv
import re
import sys
import time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results/fig4"
OUT = REPO / "data/conservation/af_models/pool"
UA = {"User-Agent": "Mozilla/5.0"}
XYP_DOM = {"Xyp2": {"Patatin"}, "Xyp3": {"Histone_HNS"}, "Xyp4": {"FKBP_N", "FKBP_C"}, "Xyp5": {"Slp"}}


def slug(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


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


def build_pool(proteome):
    pool = {x: {} for x in XYP_DOM}

    def add(x, pid, flag):
        if x in pool and pid in proteome:
            pool[x].setdefault(pid, set()).add(flag)

    for r in csv.DictReader(open(RES / "conservation_blast.tsv"), delimiter="\t"):
        if r["hit"] and r["role"] != "positive_control":
            add(r["xyp"], f"{slug(r['species'])}|{r['hit']}", "blast_" + r["call"])
    for r in csv.DictReader(open(RES / "profile_hits.tsv"), delimiter="\t"):
        add(r["xyp"], r["target"], "profile_pass" if r["passes_paper_filter"] == "yes" else "profile_partial")
    doms = {}
    for line in open(RES / "domain_layer.domtbl"):
        if line.startswith("#"):
            continue
        f = line.split()
        doms.setdefault(f[0], set()).add(f[3])
    for x, want in XYP_DOM.items():
        for pid, d in doms.items():
            if d & want:
                add(x, pid, "domain_full" if want <= d else "domain_partial")
    return pool, doms


def idmap(ids):
    """RefSeq protein ID -> list of (accession, sequence) from the UniProt ID-mapping service."""
    r = requests.post("https://rest.uniprot.org/idmapping/run", data={"from": "RefSeq_Protein", "to": "UniProtKB", "ids": ",".join(ids)}, timeout=120)
    r.raise_for_status()
    job = r.json()["jobId"]
    while True:
        s = requests.get(f"https://rest.uniprot.org/idmapping/status/{job}", timeout=60, allow_redirects=False)
        if s.status_code in (200, 303) and (s.status_code == 303 or "results" in s.text or s.json().get("jobStatus") in (None, "FINISHED")):
            break
        time.sleep(3)
    url = f"https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job}?format=tsv&fields=accession,reviewed,length,sequence"
    out = {}
    for line in requests.get(url, timeout=600).text.splitlines()[1:]:
        f = line.split("\t")
        if len(f) >= 5:
            out.setdefault(f[0], []).append((f[1], f[2] == "reviewed", f[4]))
    return out


def main():
    proteome = read_fasta(RES / "all_proteomes.faa")
    pool, doms = build_pool(proteome)
    for x, p in pool.items():
        with open(RES / f"pool_{x}.tsv", "w") as fh:
            fh.write("protein\tspecies\tlayers\tdomains\n")
            for pid, fl in sorted(p.items()):
                fh.write(f"{pid}\t{pid.split('|')[0]}\t{','.join(sorted(fl))}\t{','.join(sorted(doms.get(pid, [])))}\n")
        print(f"{x}: pool {len(p)} proteins in {len({q.split('|')[0] for q in p})} species")
    allp = sorted({pid for p in pool.values() for pid in p})
    refseq = {pid: pid.split("|")[1] for pid in allp}
    print(f"{len(allp)} unique proteins; mapping RefSeq -> UniProt ...", flush=True)
    mp = idmap(sorted(set(refseq.values())))
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, pid in enumerate(allp):
        cands = [c for c in mp.get(refseq[pid], []) if c[2] == proteome[pid]]
        cands.sort(key=lambda c: not c[1])
        status, acc, fn = "no_identical_uniprot_entry", "", ""
        for c in cands[:4]:
            f = OUT / f"AF-{c[0]}-F1-model_v6.pdb"
            if not f.exists():
                r = requests.get(f"https://alphafold.ebi.ac.uk/files/{f.name}", headers=UA, timeout=60)
                time.sleep(0.15)
                if r.status_code != 200:
                    status = "no_alphafold_model"
                    continue
                f.write_bytes(r.content)
            status, acc, fn = "ok", c[0], f.name
            break
        rows.append((pid, pid.split("|")[0], acc, status, fn))
        if i % 50 == 0:
            print(f"  {i}/{len(allp)}", flush=True)
    tmp = RES / "pool_models.tsv.tmp"
    with open(tmp, "w") as fh:
        fh.write("protein\tspecies\tuniprot\tstatus\tmodel_file\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    tmp.replace(RES / "pool_models.tsv")
    n_ok = sum(1 for r in rows if r[3] == "ok")
    print(f"models: {n_ok}/{len(rows)}; others: " + ", ".join(f"{s}={sum(1 for r in rows if r[3] == s)}" for s in ("no_identical_uniprot_entry", "no_alphafold_model")))


if __name__ == "__main__":
    sys.exit(main())
