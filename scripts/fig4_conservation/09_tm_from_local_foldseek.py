#!/usr/bin/env python3
"""Reduce the local Foldseek TM-align searches (jobs/foldseek_tm.slurm) to data/conservation/tm_scores.tsv.

Input: results/fig4/foldseek_local/<UniProt>.tsv with columns query,target,alntmscore,qtmscore,ttmscore,qcov,tcov,
taxid,taxname,theader. TM-score used = qtmscore (normalised by the Xyp model length, as for the sequence layers'
query coverage). One row per (Xyp, panel species) with the best qtmscore. Species matching is the same as in
08b_tm_scores_from_foldseek.py (binomial + synonyms). Because the search is exhaustive and the database holds the
panel's proteomes, a species absent from the output but present in `covered` really has no TM >= 0.2 hit;
a species not in `covered` is not in the database at all and must not be read as 'no homolog'.
"""
import csv
import importlib.util
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
spec = importlib.util.spec_from_file_location("tm08b", HERE / "08b_tm_scores_from_foldseek.py")
m08 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m08)


def main():
    panel = sorted({r["species"] for r in csv.DictReader(open(REPO / "results/fig4/conservation_blast.tsv"), delimiter="\t")})
    pats = {sp: re.compile(m08.SYN.get(sp, r"^" + re.escape(" ".join(sp.split()[:2])))) for sp in panel}
    acc2xyp = {v: k for k, v in m08.MODELS.items()}
    rows, covered = [], set()
    for f in sorted((REPO / "results/fig4/foldseek_local").glob("*.tsv")):
        xyp = acc2xyp.get(f.stem)
        if not xyp:
            continue
        best = {}
        for line in open(f):
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            sp = next((s for s, p in pats.items() if p.search(c[8])), None)
            if sp is None:
                continue
            covered.add(sp)
            q = float(c[3])
            if q > best.get(sp, (0,))[0]:
                best[sp] = (q, c[1], float(c[4]), c[9] if len(c) > 9 else "")
        for sp, (q, hid, t, desc) in sorted(best.items()):
            rows.append((xyp, sp, hid, q, t, desc))
        print(f"{xyp}: {len(best)} panel species with TM >= 0.2; {sum(1 for v in best.values() if v[0] >= 0.5)} with qTM >= 0.5")
    out = REPO / "data/conservation/tm_scores.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("xyp\tspecies\thit_id\ttm_score\tttm_score\ttarget_description\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]:.3f}\t{r[5]}\n")
    print(f"-> {out}\npanel species present in the database: {len(covered)} of {len(panel)}")
    print("absent from the database:", ", ".join(sorted(set(panel) - covered)) or "none")


if __name__ == "__main__":
    main()
