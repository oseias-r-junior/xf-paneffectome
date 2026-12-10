#!/usr/bin/env python3
"""Fetch host / isolation source / country / year for the 103 primary genomes from NCBI BioSample,
through the `datasets` CLI (already installed in env xf_snake).

Output: data/strain_metadata.tsv   accession, strain, host, isolation_source, geo_loc_name,
        collection_date, biosample, assembly_name

Honest limits (printed at the end): BioSample host fields are free text written by the submitter, so
"Vitis vinifera", "grape", "Vitis sp." and an empty field all occur. This script keeps the raw text and
adds nothing; the analysis script takes the first word of `host` (genus) and drops missing values.
The five strains that are not NCBI accessions (CFBP8416, Dixon, Fb7, GB514, Griffin-1) get NA unless
you fill them in by hand in the output file.

Run on CCAST (or anywhere `datasets` works), from the project root:
    micromamba activate xf_snake
    python scripts/fig1_pangenome/14_fetch_biosample_metadata.py
Then copy data/strain_metadata.tsv next to data/strain_subspecies.tsv on the laptop.
"""
import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WANT = {"host": ["host"], "isolation_source": ["isolation_source", "isolation source"],
        "geo_loc_name": ["geo_loc_name", "geographic location"], "collection_date": ["collection_date", "collection date"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", default=str(REPO / "data" / "primary_genome_accessions.txt"))
    ap.add_argument("--out", default=str(REPO / "data" / "strain_metadata.tsv"))
    a = ap.parse_args()

    accs = [ln.strip() for ln in open(a.accessions) if ln.strip()]
    gcf = [x for x in accs if x.startswith(("GCF_", "GCA_"))]
    other = [x for x in accs if x not in gcf]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("\n".join(gcf) + "\n")
        lst = fh.name
    proc = subprocess.run(["datasets", "summary", "genome", "accession", "--inputfile", lst, "--as-json-lines"],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"datasets failed:\n{proc.stderr[:800]}")

    found = {}
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        acc = rec.get("accession", "")
        bio = (rec.get("assembly_info") or {}).get("biosample") or {}
        attrs = {str(x.get("name", "")).lower(): str(x.get("value", "")) for x in bio.get("attributes", [])}
        row = {k: next((attrs[n] for n in names if n in attrs), "") for k, names in WANT.items()}
        row.update({"biosample": bio.get("accession", ""),
                    "assembly_name": (rec.get("assembly_info") or {}).get("assembly_name", ""),
                    "strain": ((rec.get("organism") or {}).get("infraspecific_names") or {}).get("strain", "")})
        found[acc.rsplit(".", 1)[0]] = row     # primary list stores BARE accessions

    cols = ["accession", "strain", "host", "isolation_source", "geo_loc_name", "collection_date",
            "biosample", "assembly_name"]
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for acc in accs:
            r = found.get(acc, {})
            vals = [acc] + [(r.get(c, "") or "NA") for c in cols[1:]]
            out.write("\t".join(v.replace("\t", " ") for v in vals) + "\n")

    n_host = sum(1 for r in found.values() if r.get("host"))
    print(f"{len(found)}/{len(gcf)} NCBI accessions resolved; {n_host} have a host in BioSample; "
          f"{len(other)} non-accession strains left as NA: {other}")
    print(f"-> {a.out}")
    print("Free-text hosts: review the file by eye before trusting any host analysis.")


if __name__ == "__main__":
    main()
