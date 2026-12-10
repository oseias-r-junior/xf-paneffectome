#!/usr/bin/env python3
"""HHblits step of the Seong & Krasileva-style similarity layers, for every Xyp.

The paper searches for homologs layer by layer (BLASTP -> HHblits -> HHsearch -> TM-align), filtering every
sequence-based output at E <= 1e-10 and bidirectional coverage >= 65 %. Here the HHblits layer is run for each
Xyp against a database made of the 36 conservation proteomes:

  1. Build an HH-suite database from results/fig4/all_proteomes.faa (every protein as a single-sequence
     entry; skipped if it already exists).
  2. For each Xyp: iterative profile search (hhblits -n 3, reporting E <= 1e-3). The Xyp's profile is built from
     the proteomes themselves, so remote homologs can pull in further remote homologs.
  3. Apply the paper's filter: E <= 1e-10 and coverage >= 65 % of BOTH the query and the target.

Why there is no HHsearch step: in the paper both HHblits and HHsearch compare the profile of one protein with the
profile of another, each profile coming from that protein's own MSA. Here the targets are single sequences, so an
HHsearch of the Xyp profile against them is the same comparison HHblits already does. A real HHsearch layer needs
a profile for each target protein (costly: one search per protein).

Needs the HH-suite (bioconda), in its own environment:
    micromamba create -y -n xf_hh -c conda-forge -c bioconda hhsuite mcl
Run as a job (sbatch jobs/hhblits_xyps.slurm), not on the login node. Needs results/fig4/xyp_queries.faa and
all_proteomes.faa from 03_run_conservation.py.

Outputs (results/fig4/): hhdb/ (database), hhblits_<Xyp>.{a3m,hhr,tab}, hhblits_hits.tsv
(columns: xyp, species, target, evalue, bits, pident, qcov, tcov, passes_paper_filter).
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DEFAULT_HH = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_hh/bin"


def run(cmd, **kw):
    # errors="replace": ffindex tools can write binary bytes to stdout; strict UTF-8 decoding killed the first run
    p = subprocess.run(cmd, capture_output=True, text=True, errors="replace", **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(map(str, cmd))}\n{(p.stderr or p.stdout)[:800]}")
    return p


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


def build_db(hh, faa, dbdir, threads):
    """Single-sequence HH-suite database: <db>_a3m, <db>_hhm and <db>_cs219 ffindex files."""
    db = dbdir / "proteomes"
    if (dbdir / "proteomes_cs219.ffdata").exists():
        print("HH database found; not rebuilt")
        return db
    dbdir.mkdir(parents=True, exist_ok=True)
    print("building HH-suite database (this is the slow part) ...")
    run([f"{hh}/ffindex_from_fasta", "-s", f"{db}_a3m.ffdata", f"{db}_a3m.ffindex", str(faa)])
    run([f"{hh}/ffindex_apply", f"{db}_a3m.ffdata", f"{db}_a3m.ffindex", "-i", f"{db}_hhm.ffindex",
         "-d", f"{db}_hhm.ffdata", "--", f"{hh}/hhmake", "-i", "stdin", "-o", "stdout", "-v", "0"])
    prefix = Path(hh).parent
    cs = [f"{hh}/cstranslate", "-f", "-x", "0.3", "-c", "4", "-I", "a3m", "-i", f"{db}_a3m", "-o", f"{db}_cs219"]
    for flag, name in (("-A", "cs219.lib"), ("-D", "context_data.lib")):
        lib = prefix / "data" / name
        if lib.exists():
            cs += [flag, str(lib)]
    run(cs)
    return db


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(REPO / "results/fig4"))
    ap.add_argument("--hh-bin", default=DEFAULT_HH)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--iterations", type=int, default=3)
    ap.add_argument("--min-cov", type=float, default=65.0)
    ap.add_argument("--max-evalue", type=float, default=1e-10)
    a = ap.parse_args()
    res = Path(a.results)
    for tool in ("hhblits", "hhmake", "ffindex_from_fasta", "ffindex_apply", "cstranslate"):
        if not Path(a.hh_bin, tool).exists():
            sys.exit(f"{tool} not found in {a.hh_bin}. Create the env: micromamba create -y -n xf_hh -c conda-forge -c bioconda hhsuite mcl")

    faa = res / "all_proteomes.faa"
    queries = read_fasta(res / "xyp_queries.faa")
    lens = {k: len(v) for k, v in read_fasta(faa).items()}
    db = build_db(a.hh_bin, faa, res / "hhdb", a.threads)

    out_rows = []
    for xyp, seq in queries.items():
        if xyp.startswith("RpoB"):
            continue
        q = res / f"hhq_{xyp}.faa"
        q.write_text(f">{xyp}\n{seq}\n")
        base = res / f"hhblits_{xyp}"
        print(f"hhblits {xyp} ({len(seq)} aa) ...")
        run([f"{a.hh_bin}/hhblits", "-i", str(q), "-d", str(db), "-n", str(a.iterations), "-e", "1e-3",
             "-cpu", str(a.threads), "-oa3m", f"{base}.a3m", "-o", f"{base}.hhr", "-blasttab", f"{base}.tab",
             "-v", "1", "-maxfilt", "1000000", "-realign_max", "100000"])
        n_hit = n_pass = 0
        for line in open(f"{base}.tab"):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            target = f[1]
            qs, qe, ts, te = int(f[6]), int(f[7]), int(f[8]), int(f[9])
            qcov = 100 * (abs(qe - qs) + 1) / len(seq)
            tcov = 100 * (abs(te - ts) + 1) / lens[target] if target in lens else 0.0
            ev = float(f[10])
            ok = ev <= a.max_evalue and qcov >= a.min_cov and tcov >= a.min_cov
            n_hit += 1
            n_pass += ok
            out_rows.append((xyp, target.split("|")[0], target, ev, float(f[11]), float(f[2]), qcov, tcov, "yes" if ok else "no"))
        print(f"  {n_hit} hits at E <= 1e-3, {n_pass} pass the paper filter (E <= {a.max_evalue:g}, coverage >= {a.min_cov:g}% both ways)")
    with open(res / "hhblits_hits.tsv", "w") as fh:
        fh.write("xyp\tspecies\ttarget\tevalue\tbits\tpident\tqcov\ttcov\tpasses_paper_filter\n")
        for r in out_rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.2e}\t{r[4]:.1f}\t{r[5]:.1f}\t{r[6]:.0f}\t{r[7]:.0f}\t{r[8]}\n")
    print(f"\n-> {res}/hhblits_hits.tsv")


if __name__ == "__main__":
    main()
