"""
Figure 2, Panel B — the two secretome/transcriptome cross-reference heatmaps.

Re-run, not new analysis: your Methods already describe this exact figure ("presence-absence
heatmaps for secretome and transcriptome profiles... using Matplotlib and Seaborn"). This script
expects the cross-reference table(s) to already exist (wherever your original heatmap inputs are
saved — check the master spreadsheet or a dedicated crossing table); wire up CROSSING_XLSX /
sheet names once you locate them.

Editorial decision already made (see PanEffectome_Parte2_Decisoes_Editoriais.docx §4): keep all
five Xyp1–5 as rows, but give the two priority candidates (Xyp2, Xyp5) a distinct
label color/marker so they stand out without removing the other three.

Run on: laptop.
"""
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# TODO: point these at your actual secretome/transcriptome crossing tables once located —
# they were not present as a clearly separate sheet in the files inspected on 2026-08-01.
# Likely candidates to check: a dedicated crossing table you may have made separately, or
# derive it fresh from the "SeqNLS" sheet (already has per-strain OMV/secretome hits, e.g. the
# "Data type" column with values like "OMVs") plus the transcriptome studies' supplementary data.
SECRETOME_SOURCE = "effector_candidates_main_tables/pangenome_reference_gene_with_PD_curated.xlsx"
PRIORITY_CANDIDATES = {"Xyp2", "Xyp5"}

def label_color(gene_label: str) -> str:
    return "#d62728" if gene_label in PRIORITY_CANDIDATES else "black"

def main():
    # Placeholder structure — replace with the real crossing matrix once wired up.
    # Rows: Xyp1..Xyp5 (or the 49 NLS/TP candidates); columns: each secretome/transcriptome study.
    example = pd.DataFrame(
        0,
        index=["Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"],
        columns=["deSouza2020", "Mendes2016", "Nascimento2016", "FeitosaJunior2019", "Ingel2023"],
    )

    for kind, df in [("secretome", example)]:
        fig, ax = plt.subplots(figsize=(8, 5))
        sns.heatmap(df, cmap="Blues", cbar_kws={"label": "detected"}, linewidths=0.5, ax=ax)
        for tick_label in ax.get_yticklabels():
            tick_label.set_color(label_color(tick_label.get_text()))
            if tick_label.get_text() in PRIORITY_CANDIDATES:
                tick_label.set_fontweight("bold")
        ax.set_title(f"Figure 2B — {kind} cross-reference")
        plt.tight_layout()
        plt.savefig(f"figures/fig2_panel_B_{kind}_heatmap.svg")
        plt.savefig(f"figures/fig2_panel_B_{kind}_heatmap.png", dpi=300)
        print(f"Saved figures/fig2_panel_B_{kind}_heatmap.{{svg,png}} (PLACEHOLDER DATA — wire up real crossing table first)")

if __name__ == "__main__":
    main()
