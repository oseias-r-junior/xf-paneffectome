#!/usr/bin/env python3
"""Figure 2B (transcriptome panel) — expression of the candidates in Pierry & Feitosa-Junior 2026.

Source: the paper's supplementary workbook, accepted at Pathogens (MDPI) and not yet public.
  Table S4  — annotation dictionary. The TPM table is keyed on IMG `XFTem_#####` ids, not PD
              locus tags, so this bridge is required: annot_2 = XFTem, annot_3 = PD.
  Table S14 — TPM per gene for Temecula1, 3 replicates x 4 conditions:
              PIM6 1d, PIM6 3d (xylem-like minimal medium) and PWG 3d, PWG 7d (nutrient-rich).

WHY NOT TABLE S21. S21 lists differentially expressed *virulence-associated* genes — a curated
set of already-characterised virulence factors. The effector candidates are hypothetical proteins
by construction (the funnel's SB_hypothetical step selects for exactly that), so none of them can
appear there: the overlap with the 89 mappable candidates is zero. That is a property of how the
two lists were built, not a negative result, and reporting it as "not differentially expressed"
would be wrong. The TPM table covers every transcribed gene and is the right source.

Replicates are averaged per condition. TPM is already within-sample normalised, so values are
comparable across conditions without further scaling.

Output: qc/fig2/pierry2026_expression.tsv  (locus_tag x condition, mean TPM)
"""
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import pandas as pd

SRC = Path("data/public_datasets/manual/Pierry_FeitosaJunior_2026_supplementary.xlsx")
OUT = Path("qc/fig2/pierry2026_expression.tsv")
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')
CONDITIONS = ["PIM6 - 1d", "PIM6 - 3d", "PWG - 3d", "PWG - 7d"]
PRETTY = {"PIM6 - 1d": "PIM6 1d", "PIM6 - 3d": "PIM6 3d",
          "PWG - 3d": "PWG 3d", "PWG - 7d": "PWG 7d"}


def norm(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def main():
    if not SRC.exists():
        sys.exit(f"Not found: {SRC}")

    d4 = pd.read_excel(SRC, "Table S4", header=1)
    bridge = {}
    for _, r in d4.iterrows():
        img, pdt = str(r.get("annot_2", "")), norm(r.get("annot_3", ""))
        if img.startswith("XFTem_") and pdt:
            bridge[img] = pdt
    print(f"Table S4 bridge: {len(bridge)} XFTem -> PD")

    d14 = pd.read_excel(SRC, "Table_S14", header=1)
    d14 = d14[d14["Name"].astype(str).str.startswith("XFTem_")]
    print(f"Table S14: {len(d14)} transcribed genes")

    rows = []
    for _, r in d14.iterrows():
        pdt = bridge.get(str(r["Name"]))
        if not pdt:
            continue
        rec = {"locus_tag": pdt, "img_id": r["Name"]}
        for cond in CONDITIONS:
            reps = [c for c in d14.columns if str(c).startswith(cond)]
            vals = pd.to_numeric(r[reps], errors="coerce").dropna()
            rec[PRETTY[cond]] = round(float(vals.mean()), 1) if len(vals) else None
            rec[f"n_{PRETTY[cond]}"] = len(vals)
        rows.append(rec)

    df = pd.DataFrame(rows).drop_duplicates("locus_tag")
    nrep = {c: df[f"n_{PRETTY[c]}"].max() for c in CONDITIONS}
    print(f"Mapped to PD: {len(df)} genes | replicates per condition: "
          + ", ".join(f"{PRETTY[c]}={nrep[c]}" for c in CONDITIONS))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    df[["locus_tag", "img_id"] + [PRETTY[c] for c in CONDITIONS]].to_csv(OUT, sep="\t", index=False)
    print(f"-> {OUT}")

    nom = Path("data/xyp_nomenclature.tsv")
    if nom.exists():
        names = pd.read_csv(nom, sep="\t").set_index("locus_tag")["xyp"].to_dict()
        hit = df[df.locus_tag.isin(names)]
        print(f"\nCandidates covered: {len(hit)}")
        core = {v: k for k, v in names.items() if v in {"Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"}}
        sub = df[df.locus_tag.isin(core.values())].copy()
        if len(sub):
            sub["xyp"] = sub["locus_tag"].map(names)
            print(sub.set_index("xyp")[[PRETTY[c] for c in CONDITIONS]].sort_index().to_string())


if __name__ == "__main__":
    main()
