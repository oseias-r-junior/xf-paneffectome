#!/usr/bin/env python3
"""Predict with ESMFold (Meta ESM Atlas API) the structure of pool proteins that have no AlphaFold DB model.

Only public genome-derived protein sequences are sent (authorised by the user, 2026-10-30). The API limits input
length (400 aa); longer proteins are skipped and reported. Models go to data/conservation/af_models/pool_esm/ and are
recorded in results/fig4/pool_models.tsv with status 'esmfold' (so every downstream table can tell AlphaFold DB
models from predicted ones). Reruns skip proteins already predicted.
"""
import csv
import re
import time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results/fig4"
OUT = REPO / "data/conservation/af_models/pool_esm"
URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"
MAXLEN = 400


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


def save(rows):
    """Atomic write: a killed run must never leave a truncated pool_models.tsv."""
    tmp = RES / "pool_models.tsv.tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(RES / "pool_models.tsv")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    proteome = read_fasta(RES / "all_proteomes.faa")
    rows = list(csv.DictReader(open(RES / "pool_models.tsv"), delimiter="\t"))
    todo = [r for r in rows if r["status"] in ("no_identical_uniprot_entry", "no_alphafold_model", "esmfold", "esmfold_failed", "too_long_for_esmfold")]
    print(f"{len(todo)} proteins without AlphaFold DB model", flush=True)
    for i, r in enumerate(todo):
        pid = r["protein"]
        seq = proteome[pid]
        fn = "ESM-" + re.sub(r"[^A-Za-z0-9._]+", "_", pid) + ".pdb"
        f = OUT / fn
        if f.exists() and f.stat().st_size > 1000:
            r.update(status="esmfold", model_file="pool_esm/" + fn)
            continue
        if len(seq) > MAXLEN:
            r.update(status="too_long_for_esmfold", model_file="")
            continue
        ok = False
        for attempt in range(4):
            try:
                resp = requests.post(URL, data=seq, headers={"Content-Type": "text/plain"}, timeout=180)
                if resp.status_code == 200 and resp.text.startswith(("HEADER", "ATOM", "PARENT", "REMARK")):
                    f.write_text(resp.text)
                    ok = True
                    break
                time.sleep(5 * (attempt + 1))
            except requests.RequestException:
                time.sleep(5 * (attempt + 1))
        r.update(status="esmfold" if ok else "esmfold_failed", model_file=("pool_esm/" + fn) if ok else "")
        time.sleep(1.0)
        if i % 10 == 0:
            print(f"  {i}/{len(todo)}", flush=True)
            save(rows)
    save(rows)
    from collections import Counter
    print(Counter(r["status"] for r in rows))


if __name__ == "__main__":
    main()
