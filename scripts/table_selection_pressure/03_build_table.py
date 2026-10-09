"""
Assemble the final selection-pressure table (or bar/forest-plot figure) combining:
  - Tajima's D (corrected) — from 01_fix_tajimas_d.py output
  - dN/dS (already computed, no rerun needed) — from the master spreadsheet's dNdS sheet
  - McDonald-Kreitman alpha / neutrality classification — from MKado output (02_prepare_mkado_input.py)

Also renders a grouped bar/forest-plot alternative — compare both before deciding table vs.
figure (with ~15 genes x 3 metrics, a figure likely reads better than a text-heavy table).

Run on: laptop.
"""
import pandas as pd
import matplotlib.pyplot as plt

TAJIMA_CSV = "figures/tajimas_d_corrected.csv"
DNDS_XLSX = "effector_candidates_main_tables/pangenome_reference_gene_with_PD_curated.xlsx"
MKADO_OUTPUT = "mkado_input/mkado_results.csv"  # produced by the actual `mkado run` command

def main():
    tajima = pd.read_csv(TAJIMA_CSV)
    dnds = pd.read_excel(DNDS_XLSX, sheet_name="dNdS")

    merged = tajima.merge(dnds, left_on="locus_tag", right_on="Gene", how="left")

    try:
        mkado = pd.read_csv(MKADO_OUTPUT)
        merged = merged.merge(mkado, on="locus_tag", how="left")
    except FileNotFoundError:
        print(f"NOTE: {MKADO_OUTPUT} not found yet — run MKado first (see docs/METHODS.md §Table.3).")
        print("Proceeding with Tajima's D + dN/dS only.")

    merged.to_csv("figures/selection_pressure_table.csv", index=False)
    print(merged.to_string(index=False))
    print("\nSaved figures/selection_pressure_table.csv")

    # quick-and-dirty forest-plot alternative
    fig, ax = plt.subplots(figsize=(8, max(4, 0.4 * len(merged))))
    ax.barh(merged["gene"], merged["tajimas_d_corrected"], color="#457b9d")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Tajima's D (corrected)")
    ax.set_title("Selection pressure — Xyp candidates vs. reference genes")
    plt.tight_layout()
    plt.savefig("figures/selection_pressure_barplot.svg")
    plt.savefig("figures/selection_pressure_barplot.png", dpi=300)
    print("Saved figures/selection_pressure_barplot.{svg,png} — compare against the table version")
    print("before deciding which goes in the manuscript.")

if __name__ == "__main__":
    main()
