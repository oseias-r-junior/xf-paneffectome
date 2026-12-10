#!/usr/bin/env python3
"""One long table: every gene (5 Xyps + reference genes) x every subspecies, with the numbers behind Fig 3A and 3C.

Joins, on (label, clade):
  04  tajimas_d_by_clade.tsv        n genomes/sequences, extra paralogue copies, S, D, informative, one-copy D
  05  tajimas_d_null_targets.tsv    percentile of D in the genome-wide null, empirical p, Benjamini-Hochberg q
  08  conservation_percentile.tsv   segregating sites per analysable column and its percentile among core genes

Writes qc/table_selection_pressure/TableS_by_subspecies_long.tsv (all genes) and
                                  TableS_xyp_by_subspecies.tsv   (the five Xyps only).

Run from the repo root:  python3 scripts/table_selection_pressure/10_xyp_by_subspecies_table.py
"""
from pathlib import Path

import pandas as pd

QC = Path("qc/table_selection_pressure")
CLADES = ["fastidiosa", "multiplex", "pauca", "morus", "sandyi"]
XYPS = ["Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"]

by = pd.read_csv(QC / "tajimas_d_by_clade.tsv", sep="\t")
nul = pd.read_csv(QC / "tajimas_d_null_targets.tsv", sep="\t")
con = pd.read_csv(QC / "conservation_percentile.tsv", sep="\t")

t = by[["gene", "label", "clade", "n_genomes_in_clade", "n_sequences_in_clade", "extra_paralogue_copies",
        "segregating_sites", "columns_analysable", "tajimas_D", "informative",
        "tajimas_D_one_copy", "D_shift_from_paralogues"]].copy()
t = t.merge(nul[["label", "clade", "percentile", "empirical_p", "p_bh", "note"]], on=["label", "clade"], how="left")
t = t.merge(con[["label", "clade", "density", "percentile_conservation"]], on=["label", "clade"], how="left")
t = t.rename(columns={"percentile": "percentile_D_null", "p_bh": "q_BH", "note": "null_note",
                      "segregating_sites": "S", "density": "S_per_analysable_column",
                      "percentile_conservation": "percentile_conservation_core"})
t["type"] = ["candidate" if l in XYPS else "reference" for l in t["label"]]
t["paralogue_flag"] = t["extra_paralogue_copies"].fillna(0).astype(int) > 0
t["clade"] = pd.Categorical(t["clade"], CLADES, ordered=True)
t["label"] = pd.Categorical(t["label"], XYPS + sorted(set(t["label"]) - set(XYPS)), ordered=True)
t = t.sort_values(["label", "clade"])
cols = ["label", "gene", "type", "clade", "n_genomes_in_clade", "n_sequences_in_clade", "extra_paralogue_copies",
        "paralogue_flag", "S", "columns_analysable", "S_per_analysable_column", "percentile_conservation_core",
        "tajimas_D", "informative", "percentile_D_null", "empirical_p", "q_BH",
        "tajimas_D_one_copy", "D_shift_from_paralogues", "null_note"]
t = t[cols]
t.to_csv(QC / "TableS_by_subspecies_long.tsv", sep="\t", index=False, float_format="%.4g")
x = t[t["type"] == "candidate"]
x.to_csv(QC / "TableS_xyp_by_subspecies.tsv", sep="\t", index=False, float_format="%.4g")

show = x[["label", "clade", "n_genomes_in_clade", "S", "tajimas_D", "informative", "percentile_D_null",
          "empirical_p", "q_BH", "paralogue_flag", "percentile_conservation_core"]]
pd.set_option("display.width", 220)
print(show.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nsmallest q_BH, any gene:")
print(t.dropna(subset=["q_BH"]).nsmallest(6, "q_BH")[["label", "clade", "tajimas_D", "empirical_p", "q_BH"]]
      .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nwrote", QC / "TableS_by_subspecies_long.tsv", "and", QC / "TableS_xyp_by_subspecies.tsv")
