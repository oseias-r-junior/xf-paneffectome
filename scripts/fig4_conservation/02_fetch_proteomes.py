#!/usr/bin/env python3
"""Download one reference proteome per species of the conservation list (NCBI `datasets` CLI).

Reads scripts/fig4_conservation/species_list.csv (the user's list, untouched) and
species_decisions.csv (use Y/N, role, taxon query, optional fixed accession). For every species
with use=Y it picks ONE assembly:
    1. the accession given in species_decisions.csv, if any;
    2. else the NCBI reference genome for the taxon query;
    3. else the first complete RefSeq assembly for the query.
The chosen assembly name is printed and stored in the manifest, so every row can be checked by eye;
nothing is hidden behind an automatic choice.

Output (data/conservation/):
    proteomes/<slug>.faa      headers rewritten to  ><slug>|<original id>
    manifest.tsv              species, niche_category, role, accession, assembly_name, n_proteins

Run on CCAST (internet works from the login node), project root, env xf_snake:
    python scripts/fig4_conservation/02_fetch_proteomes.py
"""
import csv
import json
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = REPO / "data" / "conservation"


def datasets_jsonl(args):
    p = subprocess.run(["datasets", *args, "--as-json-lines"], capture_output=True, text=True)
    return [json.loads(x) for x in p.stdout.splitlines() if x.strip()] if p.returncode == 0 else []


def pick_accession(query, fixed):
    if fixed:
        recs = datasets_jsonl(["summary", "genome", "accession", fixed])
        return fixed, (recs[0]["assembly_info"].get("assembly_name", "") if recs else "")
    for extra in (["--reference"], ["--assembly-source", "RefSeq", "--assembly-level", "complete"]):
        recs = datasets_jsonl(["summary", "genome", "taxon", query, *extra])
        if recs:
            r = recs[0]
            return r["accession"], r.get("assembly_info", {}).get("assembly_name", "")
    return None, ""


def slug(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def main():
    species = {r["species"]: r for r in csv.DictReader(open(HERE / "species_list.csv"))}
    decisions = {r["species"]: r for r in csv.DictReader(open(HERE / "species_decisions.csv"))}
    for sp, d in decisions.items():   # species added after the original list; niche comes from species_decisions.csv
        if sp not in species:
            species[sp] = {"species": sp, "niche_category": d.get("niche") or "UNCATEGORIZED"}
    (OUT / "proteomes").mkdir(parents=True, exist_ok=True)
    rows = []
    for sp, base in species.items():
        d = decisions.get(sp, {})
        if d.get("use", "Y") != "Y":
            print(f"skip   {sp} (use=N)")
            continue
        acc, aname = pick_accession(d.get("query") or sp, d.get("accession", ""))
        if not acc:
            print(f"FAILED {sp}: no assembly found for query '{d.get('query') or sp}' - give an accession in species_decisions.csv")
            continue
        with tempfile.TemporaryDirectory() as td:
            z = Path(td) / "p.zip"
            p = subprocess.run(["datasets", "download", "genome", "accession", acc, "--include", "protein", "--filename", str(z)],
                               capture_output=True, text=True)
            if p.returncode != 0:
                print(f"FAILED {sp} ({acc}): {p.stderr[:200]}")
                continue
            with zipfile.ZipFile(z) as zf:
                name = next((n for n in zf.namelist() if n.endswith("protein.faa")), None)
                if not name:
                    print(f"FAILED {sp} ({acc}): no protein.faa in package")
                    continue
                text = zf.read(name).decode()
        s = slug(sp)
        n = 0
        with open(OUT / "proteomes" / f"{s}.faa", "w") as fh:
            for line in text.splitlines():
                if line.startswith(">"):
                    n += 1
                    fh.write(f">{s}|{line[1:].split()[0]}\n")
                else:
                    fh.write(line + "\n")
        role = d.get("role") or ""
        rows.append([sp, base.get("niche_category", ""), role, acc, aname, n])
        print(f"ok     {sp:38s} {acc:16s} {n:6d} proteins  [{aname}]")
    with open(OUT / "manifest.tsv", "w") as fh:
        fh.write("species\tniche_category\trole\taccession\tassembly_name\tn_proteins\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"\n{len(rows)} proteomes -> {OUT}/proteomes ; manifest -> {OUT}/manifest.tsv")
    print("Check the assembly_name column: a wrong strain here would silently change every conservation call.")


if __name__ == "__main__":
    sys.exit(main())
