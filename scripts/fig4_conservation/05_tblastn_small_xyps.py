#!/usr/bin/env python3
"""tblastn of the small Xyps against the GENOMES of the conservation list.

Why: Xyp1 (99 aa) and Xyp3 (134 aa) are short, and short genes are often missing from annotations, so a
protein-level search can report "absent" for a gene that is present. tblastn searches the DNA in all six
frames and does not depend on annotation. A species that is 'none' at protein level but hits here is a
candidate unannotated ORF (not a proven gene: check the region before claiming it).

Calls (same logic as 03_run_conservation.py, coverage = union of HSPs on the query):
    strong   E <= 1e-10, identity >= 50 %, query coverage >= 65 %
    weak     E <= 1e-3 (relaxed from 1e-5: short queries cannot reach very low E-values)
    none     no hit at E <= 1e-3

Run on CCAST after 02 and 03 (project root, env xf_snake); needs results/fig4/xyp_queries.faa from 03:
    python scripts/fig4_conservation/05_tblastn_small_xyps.py --threads 8
    python scripts/fig4_conservation/05_tblastn_small_xyps.py --xyps Xyp1,Xyp3 --threads 8   (default)
Outputs: data/conservation/genomes/<slug>.fna, results/fig4/tblastn_small.tsv (+ printed comparison).
"""
import argparse
import csv
import re
import subprocess
import sys
import tempfile
import zipfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT_ENV = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin"
FMT = "6 qseqid sseqid pident length qstart qend qlen sstart send evalue bitscore"


def slug(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(map(str, cmd))}\n{p.stderr[:500]}")


def union_len(iv):
    iv = sorted((min(a, b), max(a, b)) for a, b in iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if ce is None or s > ce + 1:
            tot += (ce - cs + 1) if ce is not None else 0
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ((ce - cs + 1) if ce is not None else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=str(REPO / "data/conservation/manifest.tsv"))
    ap.add_argument("--queries", default=str(REPO / "results/fig4/xyp_queries.faa"))
    ap.add_argument("--protein-calls", default=str(REPO / "results/fig4/conservation_blast.tsv"))
    ap.add_argument("--xyps", default="Xyp1,Xyp3")
    ap.add_argument("--blast-bin", default=DEFAULT_ENV)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    want = set(a.xyps.split(","))
    gdir = REPO / "data/conservation/genomes"
    gdir.mkdir(parents=True, exist_ok=True)
    man = list(csv.DictReader(open(a.manifest), delimiter="\t"))

    for r in man:                                   # genomes (one assembly per species, same as the proteomes)
        dest = gdir / f"{slug(r['species'])}.fna"
        if dest.exists() and dest.stat().st_size > 0:
            continue
        with tempfile.TemporaryDirectory() as td:
            z = Path(td) / "g.zip"
            p = subprocess.run(["datasets", "download", "genome", "accession", r["accession"], "--include", "genome",
                                "--filename", str(z)], capture_output=True, text=True)
            if p.returncode != 0:
                print(f"FAILED genome {r['species']} ({r['accession']}): {p.stderr[:150]}")
                continue
            with zipfile.ZipFile(z) as zf:
                name = next((n for n in zf.namelist() if n.endswith(".fna")), None)
                text = zf.read(name).decode()
        s = slug(r["species"])
        with open(dest, "w") as fh:
            for line in text.splitlines():
                fh.write((f">{s}|{line[1:].split()[0]}" if line.startswith(">") else line) + "\n")
        print(f"genome ok: {r['species']}")

    allg = REPO / "results/fig4/all_genomes.fna"
    with open(allg, "w") as fh:
        for r in man:
            f = gdir / f"{slug(r['species'])}.fna"
            if f.exists():
                fh.write(f.read_text())
    q = REPO / "results/fig4/xyp_queries_small.faa"
    with open(q, "w") as fh:
        keep = False
        for line in open(a.queries):
            if line.startswith(">"):
                keep = line[1:].strip() in want
            if keep:
                fh.write(line)
    db = REPO / "results/fig4/allgenomes"
    run([f"{a.blast_bin}/makeblastdb", "-dbtype", "nucl", "-in", str(allg), "-out", str(db), "-logfile", "/dev/null"])
    raw = REPO / "results/fig4/tblastn_raw.tsv"
    run([f"{a.blast_bin}/tblastn", "-query", str(q), "-db", str(db), "-out", str(raw), "-outfmt", FMT,
         "-evalue", "1e-3", "-max_target_seqs", "2000", "-num_threads", str(a.threads), "-seg", "no"])

    hsps = defaultdict(list)
    for line in open(raw):
        f = line.rstrip("\n").split("\t")
        hsps[(f[0], f[1])].append((float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[8]), float(f[9]), float(f[10])))
    best = {}
    for (xyp, subj), hs in hsps.items():
        # tblastn HSPs on the same contig can be Mb apart (different loci). Pooling them would add up
        # coverage from unrelated places (first run: Xyp3 'regions' of 0.8-1.1 Mb). Keep only the HSPs
        # within 3 kb of the best-scoring one, i.e. one locus.
        top = max(hs, key=lambda h: h[8])
        lo, hi = min(top[5], top[6]), max(top[5], top[6])
        hs = [h for h in hs if min(h[5], h[6]) <= hi + 3000 and max(h[5], h[6]) >= lo - 3000]
        ql = hs[0][4]
        aln = sum(h[1] for h in hs)
        rec = {"pident": sum(h[0] * h[1] for h in hs) / aln, "qcov": 100 * union_len([(h[2], h[3]) for h in hs]) / ql,
               "evalue": min(h[7] for h in hs), "bits": sum(h[8] for h in hs),
               "where": f"{subj.split('|', 1)[1]}:{min(h[5] for h in hs)}-{max(h[6] for h in hs)}"}
        key = (xyp, subj.split("|")[0])
        if key not in best or rec["bits"] > best[key]["bits"]:
            best[key] = rec

    def call(h):
        if not h:
            return "none"
        if h["evalue"] <= 1e-10 and h["pident"] >= 50 and h["qcov"] >= 65:
            return "strong"
        return "weak"

    prot = {}
    for r in csv.DictReader(open(a.protein_calls), delimiter="\t"):
        prot[(r["xyp"], slug(r["species"]))] = r["call"]
    rows = []
    for r in man:
        s = slug(r["species"])
        for x in sorted(want):
            h = best.get((x, s))
            rows.append([x, r["species"], r["niche_category"], prot.get((x, s), "NA"), call(h),
                         f"{h['pident']:.1f}" if h else "", f"{h['qcov']:.0f}" if h else "",
                         f"{h['evalue']:.1e}" if h else "", h["where"] if h else ""])
    out = REPO / "results/fig4/tblastn_small.tsv"
    with open(out, "w") as fh:
        fh.write("xyp\tspecies\tniche\tprotein_call\ttblastn_call\tpident\tqcov\tevalue\tregion\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"\nTable -> {out}")
    print("\nWhere tblastn finds MORE than the protein search did (candidate unannotated ORFs, or remote homologs):")
    order = {"none": 0, "weak": 1, "strong": 2}
    n = 0
    for r in rows:
        if r[3] in order and order[r[4]] > order[r[3]]:
            n += 1
            print(f"  {r[0]:5s} {r[1]:34s} protein:{r[3]:6s} tblastn:{r[4]:6s} id {r[5]}% cov {r[6]}% E {r[7]}  {r[8]}")
    print(f"  ({n} cases)" if n else "  none: the proteome search was not missing anything for these queries")


if __name__ == "__main__":
    main()
