"""
Figure 1, Panel A — effector-candidate filtering funnel.

Reads the step-by-step protein counts directly from XNP_pipeline.xlsx (each sheet is one stage
of the filter) and renders a funnel/Sankey-style diagram. No new computation — this is a
re-visualization of numbers you already have.

Run on: laptop.
"""
import pandas as pd
import matplotlib.pyplot as plt

XLSX = "effector_candidates_main_tables/XNP_pipeline.xlsx"

# Order matters — this should match the actual filtering sequence described in your Methods.
# Confirm sheet names/order against the current XNP_pipeline.xlsx before trusting this list;
# it was read from the file on 2026-08-01 and may have changed if you re-ran the pipeline.
STAGE_ORDER = [
    ("all", "All pangenome proteins"),
    ("secreted_proteins", "Secreted (SignalP/SecretomeP)"),
    ("no_TMD", "No transmembrane domain"),
    ("Subcellular_Localization", "Plant-organelle localization (WolfPsort)"),
    ("SB_size_exclusion", "Size < 40 kDa"),
    ("SB_hypothetical", "Hypothetical / no known function"),
    ("NLS", "NLS motif subset"),
    ("size_exclusion", "Size exclusion (alt. branch)"),
    ("hypothetical", "Hypothetical (alt. branch)"),
    ("mTP_cTP", "Transit peptide (mTP/cTP) subset"),
]

def main():
    xl = pd.ExcelFile(XLSX)
    counts = []
    for sheet, label in STAGE_ORDER:
        if sheet not in xl.sheet_names:
            print(f"WARNING: sheet '{sheet}' not found, skipping")
            continue
        n = len(xl.parse(sheet))
        counts.append((label, n))
        print(f"{label}: {n}")

    labels, values = zip(*counts)
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.barh(labels[::-1], values[::-1], color="#2b6cb0")
    for i, v in enumerate(values[::-1]):
        ax.text(v, i, f"  {v}", va="center")
    ax.set_xlabel("Number of proteins")
    ax.set_title("Figure 1A — Effector candidate filtering funnel")
    plt.tight_layout()
    plt.savefig("figures/fig1_panel_A_funnel.svg")
    plt.savefig("figures/fig1_panel_A_funnel.png", dpi=300)
    print("Saved figures/fig1_panel_A_funnel.{svg,png}")

if __name__ == "__main__":
    main()
