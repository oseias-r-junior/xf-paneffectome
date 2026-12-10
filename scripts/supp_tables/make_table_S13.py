#!/usr/bin/env python3
"""Supplementary Table S13 - AlphaFold2-Multimer docking pilot (Supplementary Note 1).

The pilot asked whether co-folding can be used as a screen for Xyp-host protein pairs,
against go/no-go criteria fixed before the run. It did not pass. This table is the full
record, so the negative result is checkable rather than asserted.

  TableS13a_pilot_pairs.tsv       all 112 scored pairs with every interface score
  TableS13b_pilot_summary.tsv     AUCs, negative-distribution thresholds, the criteria, verdict
  TableS13c_positive_controls.tsv the 6 control complexes, with PDB deposition dates and the
                                  letter-by-letter check of each chain against the RCSB entry

Inputs (all local):
  pilot_docking/run/scores.tsv                        one row per pair, written by 03_aggregate_scores.py
  pilot_docking/run/pairs.tsv                         role and chain lengths per pair
  pilot_docking/positive_controls.tsv                 the control sequences and their PDB ids
  pilot_docking/run/control_verification_*.txt        output of verify_controls_rcsb.py
  pilot_docking/run/evaluation.md                     the figures printed by 04_evaluate_pilot.py

AUCs and percentiles are recomputed here from scores.tsv and checked against evaluation.md.

Run from the project root (paper_pan_effectome):
    python xf-effectome-pangenome/scripts/supp_tables/make_table_S13.py
"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
REPO = ROOT / "xf-effectome-pangenome"
PILOT = REPO / "pilot_docking"
RUN = PILOT / "run"
OUT = REPO / "supplementary_tables"

SCORES = ["iptm", "pdockq", "lis"]
# AlphaFold2-Multimer v3 PDB training cut-off. Controls deposited after it cannot have been
# seen during training; controls deposited before it may have been.
AF2_CUTOFF = "2021-09-30"

# Host proteins used for the Xyp2 test pairs. Names from UniProt (REST API, retrieved
# 2026-11-10); the pilot used the accession, the fragment suffix gives the residue range.
HOST = {
    "Q8H159": ("UBQ10", "Polyubiquitin 10 (ubiquitin)", "ubiquitin activates ExoU"),
    "P24704": ("CSD1", "Superoxide dismutase [Cu-Zn] 1", "SOD1 activates ExoU"),
    "O78310": ("CSD2", "Superoxide dismutase [Cu-Zn] 2, chloroplastic", "SOD1 activates ExoU"),
    "Q9SN68": ("RABF2B", "Ras-related protein RABF2b (ARA7, Rab5B)", "Rab5/Rab7 activate VipD"),
    "P31582": ("RABF2A", "Ras-related protein RABF2a (Rab5A, Rha1)", "Rab5/Rab7 activate VipD"),
    "Q9CB01": ("RABF1", "Ras-related protein RABF1 (ARA6, Rab5C)", "Rab5/Rab7 activate VipD"),
}


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        rows = [ln for ln in fh if not ln.lstrip().startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def percentile(sorted_vals, q):
    """The q-th percentile TAKEN AS AN OBSERVED VALUE (the next negative up), which is the
    convention of 04_evaluate_pilot.py and therefore the one the pre-set criterion was
    applied with. With 100 negatives the 99th percentile is the largest negative, so
    'negatives above it' is 0 by construction: that is a resolution of 1/100, not proof of
    a 1% false-positive rate. A linear-interpolation percentile would give lower
    thresholds (ipTM 0.364/0.581) and is not what was used."""
    import math
    if not sorted_vals:
        return float("nan")
    i = min(len(sorted_vals) - 1, math.ceil(q * (len(sorted_vals) - 1)))
    return sorted_vals[i]


def auc(pos, neg):
    """Mann-Whitney U / (n_pos * n_neg), ties counted as half."""
    if not pos or not neg:
        return float("nan")
    wins = sum((1.0 if p > n else 0.5 if p == n else 0.0) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))


def main():
    for f in (RUN / "scores.tsv", RUN / "pairs.tsv", PILOT / "positive_controls.tsv"):
        if not f.exists():
            sys.exit(f"not found: {f}")
    OUT.mkdir(parents=True, exist_ok=True)

    scores = {r["pair_id"]: r for r in read_tsv(RUN / "scores.tsv")}
    pairs = {r["pair_id"]: r for r in read_tsv(RUN / "pairs.tsv")}
    controls = {r["pair_id"]: r for r in read_tsv(PILOT / "positive_controls.tsv")}

    missing = set(scores) - set(pairs)
    if missing:
        print("NOTE pairs.tsv has no row for:", sorted(missing)[:5])

    by_role = {}
    for pid, s in scores.items():
        role = pairs.get(pid, {}).get("role", "unknown")
        by_role.setdefault(role, []).append(pid)
    print("scored pairs: " + ", ".join(f"{r} {len(v)}" for r, v in sorted(by_role.items()))
          + f" (total {len(scores)})")

    # the random background is labelled `random_any` in pairs.tsv
    neg_ids = by_role.get("random_any", []) or by_role.get("random_negative", [])
    pos_ids = by_role.get("positive_control", [])
    thresholds = {}
    for sc in SCORES:
        vals = sorted(float(scores[p][sc]) for p in neg_ids)
        thresholds[sc] = (percentile(vals, 0.95), percentile(vals, 0.99))

    # ---- S13a -------------------------------------------------------------------------------
    rows = []
    for pid, s in scores.items():
        p = pairs.get(pid, {})
        role = p.get("role", "unknown")
        target = p.get("target_id", "")
        acc = target.split("_")[0]
        gene, name, why = HOST.get(acc, ("", "", ""))
        pdb = controls.get(pid.removeprefix("POS__"), {}).get("pdb_id", "")
        flags = []
        for sc in SCORES:
            v = float(s[sc])
            flags += ["yes" if v > thresholds[sc][0] else "no",
                      "yes" if v > thresholds[sc][1] else "no"]
        rows.append([pid, role, p.get("bait", ""), target, gene, name, pdb,
                     p.get("bait_len", ""), p.get("target_len", ""),
                     s["iptm"], s["ptm"], s["pdockq"], s["lis"], s["mean_plddt"],
                     s["if_plddt"], s["pae_inter_mean"], s["pae_inter_min"], s["n_contacts"]]
                    + flags + [why])
    order = {"positive_control": 0, "test": 1, "cofactor": 1,
             "random_any": 2, "random_negative": 2}
    rows.sort(key=lambda r: (order.get(r[1], 9), -float(r[9])))

    header = ["pair_id", "role", "bait", "target_id", "target_gene", "target_protein_name",
              "pdb_id", "bait_length_aa", "target_length_aa",
              "ipTM", "pTM", "pDockQ", "LIS", "mean_pLDDT", "interface_pLDDT",
              "PAE_interface_mean", "PAE_interface_min", "n_interface_contacts"]
    for sc in SCORES:
        header += [f"above_95th_pct_negatives_{sc}", f"above_99th_pct_negatives_{sc}"]
    header += ["reason_this_host_protein_was_chosen"]
    with open(OUT / "TableS13a_pilot_pairs.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

    # ---- S13b -------------------------------------------------------------------------------
    summary, checks = [], []
    for sc in SCORES:
        pos = [float(scores[p][sc]) for p in pos_ids]
        neg = [float(scores[p][sc]) for p in neg_ids]
        a = auc(pos, neg)
        p95, p99 = thresholds[sc]
        n_pos_99 = sum(1 for v in pos if v > p99)
        n_neg_99 = sum(1 for v in neg if v > p99)
        summary.append([sc, f"{a:.2f}", f"{p95:.3f}", f"{p99:.3f}",
                        f"{n_pos_99}/{len(pos)}", f"{n_neg_99}/{len(neg)}",
                        "no" if a < 0.80 else "yes"])
        checks.append((sc, round(a, 2)))
    with open(OUT / "TableS13b_pilot_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["score", "AUC_positives_vs_negatives", "95th_percentile_of_negatives",
                    "99th_percentile_of_negatives", "positive_controls_above_99th",
                    "random_negatives_above_99th", "meets_preset_AUC_criterion_0.80"])
        w.writerows(summary)
        w.writerow([])
        w.writerow(["Pre-set go/no-go criteria (fixed before the run)", "", "", "", "", "", ""])
        for line in [
            "GO requires, for at least one of the three scores, all of: at least 4 positive "
            "controls available; AUC >= 0.80 of positive controls against random negatives; and "
            "at most 1% of the random negatives above the 99th percentile of the negatives",
            "the 99th percentile is taken as an observed negative value, so with 100 negatives it "
            "is the largest one and the observed false-positive rate is 0 at a resolution of 1/100",
            "the criterion was fixed in the docstring of 04_evaluate_pilot.py before the test pairs "
            "were looked at, and was not relaxed afterwards",
        ]:
            w.writerow(["criterion", line, "", "", "", "", ""])
        w.writerow(["verdict", "NO-GO: no score reaches AUC 0.80 (best: LIS 0.77), and only 3 of the "
                    "6 positive controls exceed the 99th percentile of the negatives on ipTM and LIS "
                    "(0 of 6 on pDockQ). The screen was not scaled up and Xyp5 was not run.",
                    "", "", "", "", ""])
        w.writerow(["test pairs", "no Xyp2-host pair exceeded the negative distribution on any score "
                    "(highest ipTM 0.42 against a 95th percentile of 0.450)", "", "", "", "", ""])
        w.writerow(["setup", "ColabFold 1.6.3, AlphaFold2-Multimer v3, 1 model, 3 recycles, no "
                    "relaxation, MMseqs2 server MSAs; NDSU CCAST Thunder Prime, NVIDIA A10 24 GB",
                    "", "", "", "", ""])

    # ---- S13c -------------------------------------------------------------------------------
    log = next(iter(sorted(RUN.glob("control_verification_*.txt"), reverse=True)), None)
    dates, verified = {}, {}
    if log:
        cur = None
        # utf-8-sig: the log may have been written by PowerShell, which prepends a BOM
        for ln in log.read_text(encoding="utf-8-sig").splitlines():
            m = re.match(r"^== (\S+) \((\w+)\)", ln)
            if m:
                cur = m.group(1)
                verified[cur] = []
                continue
            m = re.match(r"\s*deposited (\S+), released (\S+)", ln)
            if m and cur:
                dates[cur] = (m.group(1), m.group(2).rstrip(","))
            if cur and "EXACT substring" in ln:
                verified[cur].append(ln.strip())
    ctl_rows = []
    for pid, c in controls.items():
        dep, rel = dates.get(pid, ("", ""))
        # scores.tsv and pairs.tsv prefix the control pair ids with POS__
        s = scores.get(f"POS__{pid}") or scores.get(pid) or {}
        ctl_rows.append([pid, c.get("pdb_id", ""), dep, rel,
                         ("post-cutoff (cannot have been in training)" if dep > AF2_CUTOFF
                          else "pre-cutoff (may have been in training)" if dep else ""),
                         len(c.get("seq_a", "")), len(c.get("seq_b", "")),
                         s.get("iptm", ""), s.get("pdockq", ""), s.get("lis", ""),
                         "yes" if float(s.get("iptm", 0)) > thresholds["iptm"][1] else "no",
                         "both chains are exact substrings of the RCSB entity sequences"
                         if len(verified.get(pid, [])) == 2 else "check the verification log",
                         c.get("note", "")])
    ctl_rows.sort(key=lambda r: -float(r[7] or 0))
    for r in ctl_rows:
        if not r[2] or not r[7]:
            print(f"  NOTE control {r[0]}: missing "
                  + ", ".join(x for x, v in (("PDB dates", r[2]), ("scores", r[7])) if not v))
    with open(OUT / "TableS13c_positive_controls.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pair_id", "pdb_id", "pdb_deposited", "pdb_released",
                    f"relative_to_AF2_Multimer_training_cutoff_{AF2_CUTOFF}",
                    "chain_A_length_aa", "chain_B_length_aa", "ipTM", "pDockQ", "LIS",
                    "above_99th_pct_of_negatives_ipTM", "sequence_verification", "note"])
        w.writerows(ctl_rows)

    # ---- checks against evaluation.md -------------------------------------------------------
    print("recomputed from scores.tsv:")
    expected = {}
    ev = RUN / "evaluation.md"
    if ev.exists():
        for ln in ev.read_text(encoding="utf-8").splitlines():
            cells = [c.strip() for c in ln.split("|")]
            if len(cells) > 5 and cells[1] in SCORES:
                expected[cells[1]] = (float(cells[2]), float(cells[3]), float(cells[4]),
                                      cells[5], cells[6])
    bad = False
    for sc, got in checks:
        want = expected.get(sc)
        p95, p99 = thresholds[sc]
        if want is None:
            print(f"  AUC {sc:7s} {got:.2f}   (no row in evaluation.md)")
            continue
        ok = (abs(got - want[0]) < 0.005 and abs(p95 - want[1]) < 0.0005
              and abs(p99 - want[2]) < 0.0005)
        bad |= not ok
        print(f"  {sc:7s} AUC {got:.2f} (md {want[0]}) | 95th {p95:.3f} (md {want[1]}) | "
              f"99th {p99:.3f} (md {want[2]}) {'ok' if ok else '<-- MISMATCH'}")
    for sc in SCORES:
        want = expected.get(sc)
        if want:
            print(f"  {sc:7s} positives above 99th: md says {want[3]}; negatives: md says {want[4]}")
    if bad:
        print("  WARNING: recomputed values differ from evaluation.md - resolve before use.")
    print(f"\nwrote TableS13a_pilot_pairs.tsv ({len(rows)} rows), TableS13b_pilot_summary.tsv, "
          f"TableS13c_positive_controls.tsv ({len(ctl_rows)} rows)")


if __name__ == "__main__":
    main()
