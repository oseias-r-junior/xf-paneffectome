# Figure 2, Panel A — schematic outline (for manual BioRender layout)

Not scriptable — BioRender is a manual design tool. Suggested box/arrow outline, styled after
the layout logic of the Nature paper you linked, but with your actual sources:

1. **Box 1 — Public omics data** (small icons/logos or labels for each source):
   - Secretome studies: de Souza et al. 2020; Mendes et al. 2016; Nascimento et al. 2016;
     Feitosa-Junior et al. 2019; Ingel et al. 2023
   - Transcriptome studies: Ciraulo et al. 2010; Wang & Lindow 2012; Chen & De La Fuente 2020;
     Ruf et al. (extracellular-vesicle/sRNA transcriptome paper); **Pierry, Feitosa-Junior,
     Martins-Junior, Barbosa, da Silva & Zaini** — your own bioRxiv preprint (2025,
     doi:10.1101/2025.08.15.669762) on virulence gene expression under nutrient-rich vs.
     xylem-like conditions. Cite as a preprint for now (expected MDPI publication in 2–3 weeks,
     likely after this paper's own preprint target date — update the citation once it's out, but
     don't wait on it).
2. **Arrow ->** "standardize to Temecula1 locus tags (PDxxxx)"
3. **Box 2 — Candidate pool** — the NLS/TP-positive subset of your 421 candidates (49 proteins:
   27 NLS, 23 TP, 1 overlapping)
4. **Arrow ->** "cross-reference: is this candidate detected in any public secretome/transcriptome
   dataset?"
5. **Box 3 — Output** -> arrow into Panel B (the two heatmaps built by `02_plot_heatmaps.py`)

Keep this panel free of any data (no heatmap cells, no gene names) — just the workflow. See
`docs/METHODS.md` §2A for the reasoning on why the illustration and the data panel should be visually
and conceptually separate.
