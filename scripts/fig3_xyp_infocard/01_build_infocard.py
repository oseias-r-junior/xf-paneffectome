"""
Figure 3 / Table — Xyp2 & Xyp5 information card.

Pulls every field that's already computed out of the master spreadsheet. Run on: laptop.
"""
import pandas as pd

XLSX = "effector_candidates_main_tables/pangenome_reference_gene_with_PD_curated.xlsx"

# TODO: confirm the exact gene_name / pangenome_group_gene identifiers for Xyp2 and Xyp5 —
# cross-referenced from the manuscript/notebooks as PD0044 (Xyp2) and PD1055 (Xyp5), but confirm
# against `xfpd_track`/`group_name_track` sheets since locus tags and internal pangenome group
# IDs are not always 1:1 in this spreadsheet.
TARGETS = {"Xyp2": "PD0044", "Xyp5": "PD1055"}

def main():
    xl = pd.ExcelFile(XLSX)
    pan_ref = xl.parse("pan_genome_reference")
    mw = xl.parse("MW")
    signalp = xl.parse("SignalP")
    secretomep = xl.parse("SecretomeP")

    rows = []
    for label, pd_tag in TARGETS.items():
        row = {"Xyp": label, "locus_tag": pd_tag}

        ann = pan_ref[pan_ref["gene_name"].astype(str).str.contains(pd_tag, na=False)]
        row["annotation"] = ann["unified_annotation"].iloc[0] if len(ann) else "NOT FOUND — check ID mapping"

        mw_row = mw[mw["gene_name"].astype(str).str.contains(pd_tag, na=False)]
        if len(mw_row):
            row["length_aa"] = mw_row["length"].iloc[0]
            row["MW_Da"] = mw_row["MW"].iloc[0]
            row["pI"] = mw_row["PI"].iloc[0]
        else:
            row["length_aa"] = row["MW_Da"] = row["pI"] = "NOT FOUND"

        sp_row = signalp[signalp.iloc[:, 0].astype(str).str.contains(pd_tag, na=False)]
        row["signalp_result"] = sp_row.iloc[0, 1] if len(sp_row) else "check SignalP sheet manually (header row offset)"

        sec_row = secretomep[secretomep["Sequence name"].astype(str).str.contains(pd_tag, na=False)] \
            if "Sequence name" in secretomep.columns else pd.DataFrame()
        row["secretomep_score"] = sec_row["SecP score"].iloc[0] if len(sec_row) else "check SecretomeP sheet manually"

        rows.append(row)

    out = pd.DataFrame(rows)
    print(out.to_string(index=False))
    out.to_csv("figures/fig3_xyp_infocard.csv", index=False)
    print("\nSaved figures/fig3_xyp_infocard.csv — format into a table/figure once values are confirmed.")
    print("\nSTILL MISSING (not in spreadsheet, need separate lookup):")
    print("  - Per-residue pLDDT plot from your existing ParaFold/AlphaFold2 model for each protein")
    print("  - Optional: ColabFold-Multimer result vs. importin-alpha / TOM-TIC (see 02_colabfold_multimer_notes.md)")

if __name__ == "__main__":
    main()
