#!/usr/bin/env python3
"""Iterative profile search (jackhmmer, HMMER3) of every Xyp against the 36 conservation proteomes.

Stand-in for the HHblits layer of Seong & Krasileva (BLASTP -> HHblits -> HHsearch -> TM-align) when the HH-suite
database cannot be built. Same idea (the Xyp's profile is rebuilt from its own hits over 3 iterations, so remote
homologs can pull in further remote homologs) and the SAME filter as the paper: E <= 1e-10 and coverage >= 65 % of
the query AND of the target. Differences to state in the Methods: jackhmmer compares a profile with SEQUENCES, while
HHblits compares profile with profile and is more sensitive; no HHsearch step (see 07_hhblits_xyps.py for why it
adds nothing against single-sequence targets).

Needs only HMMER (already in env xf_prokka) and results/fig4/{xyp_queries,all_proteomes}.faa from 03.
Run as a job:  sbatch jobs/jackhmmer_xyps.slurm
Output: results/fig4/profile_hits.tsv  (same columns as hhblits_hits.tsv; pident is not available -> 0.0)
"""
import argparse
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT_HMMER = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin"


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
    ap.add_argument("--results", default=str(REPO / "results/fig4"))
    ap.add_argument("--hmmer-bin", default=DEFAULT_HMMER)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--iterations", type=int, default=3)
    ap.add_argument("--min-cov", type=float, default=65.0)
    ap.add_argument("--max-evalue", type=float, default=1e-10)
    a = ap.parse_args()
    res = Path(a.results)
    jh = Path(a.hmmer_bin) / "jackhmmer"
    if not jh.exists():
        sys.exit(f"jackhmmer not found at {jh}")

    queries = {k: v for k, v in read_fasta(res / "xyp_queries.faa").items() if not k.startswith("RpoB")}
    db = res / "all_proteomes.faa"
    lens = {k: len(v) for k, v in read_fasta(db).items()}
    rows = []
    for xyp, seq in queries.items():
        q = res / f"jh_{xyp}.faa"
        q.write_text(f">{xyp}\n{seq}\n")
        dom = res / f"jackhmmer_{xyp}.domtbl"
        print(f"jackhmmer {xyp} ({len(seq)} aa), {a.iterations} iterations ...", flush=True)
        p = subprocess.run([str(jh), "-N", str(a.iterations), "--incE", "1e-3", "-E", "1e-3", "--cpu", str(a.threads),
                            "--noali", "-o", "/dev/null", "--domtblout", str(dom), str(q), str(db)],
                           capture_output=True, errors="replace")
        if p.returncode != 0:
            sys.exit(f"jackhmmer failed for {xyp}:\n{p.stderr[:500]}")
        per = defaultdict(lambda: {"e": 1e9, "bits": 0.0, "q": [], "t": []})
        for line in open(dom):
            if line.startswith("#"):
                continue
            f = line.split()
            target = f[0]
            d = per[target]
            d["e"] = min(d["e"], float(f[6]))
            d["bits"] = max(d["bits"], float(f[7]))
            d["q"].append((int(f[15]), int(f[16])))       # hmm (query profile) coordinates
            d["t"].append((int(f[17]), int(f[18])))       # alignment coordinates on the target
        n_pass = 0
        for target, d in per.items():
            qcov = 100 * union_len(d["q"]) / len(seq)
            tcov = 100 * union_len(d["t"]) / lens[target] if target in lens else 0.0
            ok = d["e"] <= a.max_evalue and qcov >= a.min_cov and tcov >= a.min_cov
            n_pass += ok
            rows.append((xyp, target.split("|")[0], target, d["e"], d["bits"], 0.0, qcov, tcov, "yes" if ok else "no"))
        print(f"  {len(per)} hits at E <= 1e-3, {n_pass} pass the paper filter "
              f"(E <= {a.max_evalue:g}, coverage >= {a.min_cov:g}% both ways)")
    with open(res / "profile_hits.tsv", "w") as fh:
        fh.write("xyp\tspecies\ttarget\tevalue\tbits\tpident\tqcov\ttcov\tpasses_paper_filter\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.2e}\t{r[4]:.1f}\t{r[5]:.1f}\t{r[6]:.0f}\t{r[7]:.0f}\t{r[8]}\n")
    print(f"\n-> {res}/profile_hits.tsv")


if __name__ == "__main__":
    main()
