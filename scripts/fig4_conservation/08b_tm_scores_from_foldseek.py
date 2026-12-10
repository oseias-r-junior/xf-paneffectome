#!/usr/bin/env python3
"""TM-scores for the structure layer from the cached Foldseek answers (08_foldseek_tm.py).

The server returns the alignment and the C-alpha coordinates of the target in the target's own frame, not a
TM-score. For each alignment the query model is superposed on the target over the aligned residues by maximising
the TM-score (fragment seeds + iterative refinement, as in the TMscore program), and TM = sum 1/(1+(d/d0)^2) / L_query
with d0 from the query length. This is the TM-score OF FOLDSEEK'S ALIGNMENT (the alignment is fixed), so it can
only underestimate what a free TM-align would reach; it is never inflated.

Hits are reduced to the best TM-score per (Xyp, species of the conservation panel) -> data/conservation/tm_scores.tsv
(columns xyp, species, hit_id, tm_score, source_db, target_description). Taxa are matched on genus + species name
(plus a few synonyms below). A species with no row means NO STRUCTURAL HIT IN THE SEARCHED DATABASES, which for
afdb-proteome also covers 'species not in the database'; the table `tm_coverage` printed at the end lists which
panel species the databases cover at all, so absence is interpretable only for covered species.
"""
import csv
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MODELS = {"Xyp2": "B2I673", "Xyp3": "B2I978", "Xyp4": "B2I5M5", "Xyp5": "B2I5A4"}
# panel species -> regex on Foldseek taxName (binomial is matched automatically; these are the synonyms)
SYN = {
    "Xanthomonas euvesicatoria": r"Xanthomonas (euvesicatoria|campestris pv\. vesicatoria)",
    "Xanthomonas citri": r"Xanthomonas (citri|axonopodis pv\. citri)",
    "Pseudomonas syringae DC3000": r"Pseudomonas syringae pv\. tomato",
    "Escherichia coli K-12": r"Escherichia coli( str\.)? K-12",
    "Xylella fastidiosa 9a5c": r"Xylella fastidiosa 9a5c",
    "Xylella fastidiosa Temecula1": r"Xylella fastidiosa( subsp\. fastidiosa)? Temecula1",
    "Xylella taiwanensis PLS229": r"Xylella taiwanensis",
}


def kabsch(P, Q):
    """Rotation R and translation t so that P @ R.T + t best fits Q (least squares)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - pc @ R.T


def tm_fixed_alignment(P, Q, lnorm):
    """Max TM-score for paired points P (query) / Q (target) normalised by lnorm."""
    n = len(P)
    if n < 4:
        return 0.0
    d0 = max(0.5, 1.24 * (max(lnorm, 19) - 15) ** (1 / 3) - 1.8)
    dsearch = min(max(d0, 4.5), 8.0)
    best = 0.0
    for frag in sorted({n, max(4, n // 2), max(4, n // 4), 4}, reverse=True):
        step = max(1, frag // 2)
        for s in range(0, n - frag + 1, step):
            idx = np.arange(s, s + frag)
            for _ in range(12):
                if len(idx) < 3:
                    break
                R, t = kabsch(P[idx], Q[idx])
                d = np.linalg.norm(P @ R.T + t - Q, axis=1)
                tm = (1 / (1 + (d / d0) ** 2)).sum() / lnorm
                best = max(best, tm)
                cut = dsearch
                new = np.where(d < cut)[0]
                while len(new) < 3 and cut < 50:
                    cut += 0.5
                    new = np.where(d < cut)[0]
                if len(new) == len(idx) and np.all(new == idx):
                    break
                idx = new
    return best


def read_ca(pdb):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in open(pdb) if l.startswith("ATOM") and l[12:16].strip() == "CA"])


def main():
    panel = sorted({r["species"] for r in csv.DictReader(open(REPO / "results/fig4/conservation_blast.tsv"), delimiter="\t")})
    pats = {sp: re.compile(SYN.get(sp, r"^" + re.escape(" ".join(sp.split()[:2])))) for sp in panel}
    rows, covered = [], {}
    for xyp, acc in MODELS.items():
        f = REPO / f"results/fig4/foldseek_raw/{xyp}_tmalign.json"
        if not f.exists():
            continue
        ca = read_ca(REPO / f"data/conservation/af_models/AF-{acc}-F1-model_v6.pdb")
        best = {}
        for db in json.load(open(f))["result"]["results"]:
            for a in (db["alignments"][0] if db["alignments"] else []):
                sp = next((s for s, p in pats.items() if p.search(a["taxName"])), None)
                if sp is None:
                    continue
                covered.setdefault(sp, set()).add(db["db"])
                t = np.array([float(x) for x in a["tCa"].split(",")]).reshape(-1, 3)
                qpos = np.cumsum([c != "-" for c in a["qAln"]]) - 1 + a["qStartPos"] - 1
                tpos = np.cumsum([c != "-" for c in a["dbAln"]]) - 1
                keep = [k for k, (qc, dc) in enumerate(zip(a["qAln"], a["dbAln"])) if qc != "-" and dc != "-"]
                P = ca[[qpos[k] for k in keep]]
                Q = t[[tpos[k] for k in keep]]
                tm = tm_fixed_alignment(P, Q, len(ca))
                if tm > best.get(sp, (0,))[0]:
                    best[sp] = (tm, a["target"].split()[0], db["db"], a["target"])
        for sp, (tm, hid, dbn, desc) in sorted(best.items()):
            rows.append((xyp, sp, hid, tm, dbn, desc))
        print(f"{xyp}: {len(best)} panel species with a structural hit; "
              f"{sum(1 for v in best.values() if v[0] >= 0.5)} with TM >= 0.5")
    out = REPO / "data/conservation/tm_scores.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("xyp\tspecies\thit_id\ttm_score\tsource_db\ttarget_description\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]}\t{r[5]}\n")
    print(f"-> {out}")
    print("panel species the searched databases cover at all:", len(covered), "of", len(panel))
    print("not covered:", ", ".join(sorted(set(panel) - set(covered))))


if __name__ == "__main__":
    main()
