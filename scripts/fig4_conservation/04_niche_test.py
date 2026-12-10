#!/usr/bin/env python3
"""Does conservation of a Xyp track plant pathogenicity, once taxonomy is held fixed?

DESIGN (fixed 2026-10-28 in design.csv, before the new species were run; do not retune it after seeing
results). The first 26-species run showed that strong homologs follow the FAMILY (Xanthomonadaceae),
not the niche. So:
  1. Species of one genus/clade are collapsed into one LINEAGE UNIT (call = strongest member), so that
     four Xanthomonas count once, not four times.
  2. (a) Stratified test: plant pathogen vs non-pathogen, Mantel-Haenszel over two strata
        (Xanthomonadaceae / other), on lineage units, 'present' = a strong homolog exists.
     (b) Matched pairs of close relatives that differ in niche: exact sign test on discordant pairs.
  3. The family effect itself is reported (Xanthomonadaceae vs other), because that is the confounder.
Expect LOW POWER: with ~30 lineage units and 4 pairs, only large effects can reach significance. The
smallest possible two-sided p of a 4-pair sign test is 0.125; treat (b) as descriptive.

Species whose RpoB sensitivity control is not 'strong' are excluded (their proteome cannot be trusted).

Run after 03_run_conservation.py (project root, env xf_snake):
    python scripts/fig4_conservation/04_niche_test.py
"""
import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "scripts" / "fig1_pangenome"))
from stats_utils import cmh_tables, fisher_two_sided, odds_ratio  # noqa: E402

XYPS = ["Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"]


def sign_test(pos, neg):
    n = pos + neg
    if n == 0:
        return float("nan")
    k = min(pos, neg)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast", default=str(REPO / "results/fig4/conservation_blast.tsv"))
    ap.add_argument("--design", default=str(HERE / "design.csv"))
    a = ap.parse_args()

    calls = defaultdict(dict)          # species -> xyp -> call
    ctrl_bad = set()
    for r in csv.DictReader(open(a.blast), delimiter="\t"):
        if r["xyp"] == "RpoB_ctrl":
            if r["call"] != "strong":
                ctrl_bad.add(r["species"])
        else:
            calls[r["species"]][r["xyp"]] = r["call"]
    if ctrl_bad:
        print(f"Excluded (RpoB control not strong): {sorted(ctrl_bad)}")

    design = [r for r in csv.DictReader(l for l in open(a.design) if not l.startswith("#"))]
    units = {}                          # lineage_unit -> dict
    species_rows = {}
    for d in design:
        sp = d["species"]
        if sp not in calls or sp in ctrl_bad:
            print(f"  (not in results or excluded: {sp})")
            continue
        species_rows[sp] = d
        u = units.setdefault(d["lineage_unit"], {"stratum": d["family_stratum"], "pp": d["plant_pathogen"],
                                                 "members": [], "strong": {x: False for x in XYPS}})
        u["members"].append(sp)
        for x in XYPS:
            if calls[sp].get(x) == "strong":
                u["strong"][x] = True
    print(f"\n{len(species_rows)} species -> {len(units)} lineage units "
          f"({sum(u['pp'] == 'Y' for u in units.values())} plant-pathogen, {sum(u['pp'] == 'N' for u in units.values())} other)")

    for x in XYPS:
        print(f"\n=================== {x}")
        # family effect (the confounder)
        fam = {s: [0, 0] for s in ("Xanthomonadaceae", "other")}
        for u in units.values():
            fam[u["stratum"]][0 if u["strong"][x] else 1] += 1
        a1, b1 = fam["Xanthomonadaceae"]
        c1, d1 = fam["other"]
        orr, lo, hi = odds_ratio(a1, b1, c1, d1)
        print(f"  family effect: strong homolog in {a1}/{a1 + b1} Xanthomonadaceae units vs {c1}/{c1 + d1} others  "
              f"(OR {orr:.1f} [{lo:.1f}-{hi:.1f}], Fisher p = {fisher_two_sided(a1, b1, c1, d1):.2g})")
        # (a) stratified plant-pathogen contrast
        tabs, shown = [], []
        for s in ("Xanthomonadaceae", "other"):
            t = [0, 0, 0, 0]   # path+, path-, non+, non-
            for u in units.values():
                if u["stratum"] != s:
                    continue
                pres = u["strong"][x]
                if u["pp"] == "Y":
                    t[0 if pres else 1] += 1
                else:
                    t[2 if pres else 3] += 1
            tabs.append(tuple(t))
            shown.append(f"{s}: pathogens {t[0]}/{t[0] + t[1]} vs non-pathogens {t[2]}/{t[2] + t[3]}")
        mh, chi2, p, used = cmh_tables(tabs)
        print("  (a) " + " | ".join(shown))
        print(f"      Mantel-Haenszel over {used} usable strata: OR = {mh:.2f}, p = {p:.2g}")
        # (b) matched pairs
        pairs = defaultdict(dict)
        for sp, d in species_rows.items():
            if d["pair_id"]:
                pairs[d["pair_id"]][d["pair_role"]] = (sp, units[d["lineage_unit"]]["strong"][x])
        pos = neg = 0
        parts = []
        for pid, pr in sorted(pairs.items()):
            if "pathogen" in pr and "non_pathogen" in pr:
                pa, na = pr["pathogen"][1], pr["non_pathogen"][1]
                parts.append(f"{pid}:{'P+' if pa else 'P-'}/{'N+' if na else 'N-'}")
                pos += pa and not na
                neg += na and not pa
        print(f"  (b) pairs {' '.join(parts)} | discordant: pathogen-only {pos}, non-pathogen-only {neg}, "
              f"exact sign test p = {sign_test(pos, neg):.3g}")

    print("\nLow power by construction (see header). Absence of significance is not evidence of no niche effect;"
          "\nthe family pattern is the robust finding.")


if __name__ == "__main__":
    main()
