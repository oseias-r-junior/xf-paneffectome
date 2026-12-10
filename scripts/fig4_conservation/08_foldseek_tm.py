#!/usr/bin/env python3
"""Structure layer (TM-align mode of the Foldseek web server) for the network figure.

Sends the public AlphaFold DB models of the Xyps (data/conservation/af_models/) to https://search.foldseek.com
against afdb-proteome and pdb100, in TM-align mode, and keeps every alignment with its taxon. The hits are then
reduced to ONE row per (Xyp, species of the conservation panel) = best TM-score, written to
data/conservation/tm_scores.tsv, which 06_build_networks.py reads (nodes with TM >= 0.5 that no sequence layer found).

Only AlphaFold DB models (public) are submitted; no collaborator data. Provenance goes to results/fig4/foldseek_queries.md.
Raw server answers are cached in results/fig4/foldseek_raw/ so reruns do not resend anything.
"""
import argparse
import json
import time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
API = "https://search.foldseek.com/api"
# Xyp -> AlphaFold DB model (UniProt, X. fastidiosa M23; identical to Temecula1 except Xyp5 = residues 67-173)
MODELS = {"Xyp2": "B2I673", "Xyp3": "B2I978", "Xyp4": "B2I5M5", "Xyp5": "B2I5A4"}
DBS = ["afdb-proteome", "pdb100"]


def submit(pdb, mode, dbs):
    data = [("mode", mode)] + [("database[]", d) for d in dbs]
    with open(pdb, "rb") as fh:
        r = requests.post(f"{API}/ticket", data=data, files={"q": fh}, timeout=120)
    r.raise_for_status()
    return r.json()["id"]


def wait(ticket):
    for _ in range(240):
        j = requests.get(f"{API}/ticket/{ticket}", timeout=60).json()
        if j.get("status") == "COMPLETE":
            return
        if j.get("status") == "ERROR":
            raise RuntimeError(f"foldseek ticket {ticket} failed: {j}")
        time.sleep(5)
    raise TimeoutError(ticket)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", default="tmalign")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    raw = REPO / "results/fig4/foldseek_raw"
    raw.mkdir(parents=True, exist_ok=True)
    for xyp, acc in MODELS.items():
        if a.only and xyp not in a.only:
            continue
        out = raw / f"{xyp}_{a.mode}.json"
        if out.exists():
            print(f"{xyp}: cached")
            continue
        pdb = REPO / f"data/conservation/af_models/AF-{acc}-F1-model_v6.pdb"
        t = submit(pdb, a.mode, DBS)
        print(f"{xyp}: ticket {t}", flush=True)
        wait(t)
        r = requests.get(f"{API}/result/{t}/0", timeout=300)
        r.raise_for_status()
        out.write_text(json.dumps({"ticket": t, "model": acc, "result": r.json()}))
        print(f"{xyp}: saved {out.name}")
        time.sleep(2)


if __name__ == "__main__":
    main()
