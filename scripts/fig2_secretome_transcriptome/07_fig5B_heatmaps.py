#!/usr/bin/env python3
"""Figure 5B -- published evidence for the candidate Xyps (publication layout of 02_plot_heatmaps.py).

Differences from 02_plot_heatmaps.py (which is kept for the older Figure 2B):
  * PROTEIN-level evidence (abundance, strain ratio, secretome / vesicle detection) is drawn in a warm palette and
    RNA-level evidence (co-expression module, differential expression, regulon) in a cool one, each under its own
    header band, with a wider gap between the two families.
  * Columns carry the STRAIN, plus a superscript key letter (a-g) that stands for the study; the key goes to the
    legend (written to qc/fig2/fig5B_column_key.md), so no author names appear in the figure.
  * All five named Xyps (Xyp1-Xyp5) are bold and boxed with a dashed outline across every block.
  * WGCNA modules are shown as Module 1/2/3 (1 = dimgrey, 2 = darkgrey, 3 = silver).
  * No title, no footnote, larger fonts; colour bars sit in their own gutters.

Run from the project root (needs qc/fig2/*, effector_candidates_main_tables/XNP_pipeline.xlsx, data/xyp_nomenclature.tsv):
    python3 xf-effectome-pangenome/scripts/fig2_secretome_transcriptome/07_fig5B_heatmaps.py
"""
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

XNP = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
CROSSREF = Path("qc/fig2/crossref_long.tsv")
ABUND = Path("qc/fig2/omv_abundance_wide.tsv")
RATIO = Path("qc/fig2/desouza2020_strain_ratio.tsv")
MODULES = Path("qc/fig2/wgcna_modules.tsv")
NOMENCLATURE = Path("data/xyp_nomenclature.tsv")
OUT = Path("figures")
KEY_OUT = Path("qc/fig2/fig5B_column_key.md")
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')

XYPS = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3", "PD1168": "Xyp4", "PD1055": "Xyp5"}
HIGHLIGHT = set(XYPS.values())
SECRETOME_KINDS = {"secretome", "extracellular_vesicles"}
ABUND_STRAINS = ["Temecula1", "9a5c", "Fb7"]
DROP_BINARY = {"Feitosa-Junior (2019)", "de Souza (2020)"}      # already shown as the abundance / ratio blocks

# study label as built from crossref_long.tsv -> (strain shown on the column, key letter)
STUDY_COL = {"Mendes (2016)": ("9a5c", "c"), "Ruf (2025)": ("Temecula1", "d"),
             "Chen (2019)": ("Temecula1", "f"), "rpfF regulon": ("Temecula1", "g")}
KEY = [("a", "Feitosa-Junior et al. 2019", "OMV proteomics, Temecula1, 9a5c and Fb7 (quantified: share of Scaffold Score per 10,000)"),
       ("b", "de Souza et al. 2020", "secretome, Fb7 vs 9a5c (log2 ratio)"),
       ("c", "Mendes et al. 2016", "secretome, 9a5c"),
       ("d", "Ruf et al. 2025", "extracellular vesicles, Temecula1"),
       ("e", "Pierry et al. 2026 (preprint)", "WGCNA co-expression modules"),
       ("f", "Chen & De La Fuente (study label 'Chen 2019')", "RNA-seq differential expression, Temecula1 (q < 0.05)"),
       ("g", "Wang, Li & Lindow 2012", "RpfF regulon, Temecula1")]

# modules: 1 = dimgrey, 2 = darkgrey, 3 = silver (the WGCNA colour names are internal labels, not drawn)
MODULE_ORDER = ["dimgrey", "darkgrey", "silver"]
MODULE_NAME = {"dimgrey": "Module 1", "darkgrey": "Module 2", "silver": "Module 3"}
MODULE_TRAIT = {"Module 1": "9a5c-associated (r = +0.38)", "Module 2": "Temecula1-associated (r = +0.55)",
                "Module 3": "early exponential (r = +0.67)"}
MODULE_COLORS = {"dimgrey": "#3aa6a0", "darkgrey": "#8d99ae", "silver": "#1f3b5c"}

PROT = "#a1431f"      # protein family: warm
RNA = "#4a90b8"       # RNA family: cool
GREY_BAD = "#e8e8e8"
FS_TICK, FS_TITLE, FS_BAND = 9.5, 11, 13


def norm(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def xyp_names(pds):
    mapping = dict(XYPS)
    if NOMENCLATURE.exists():
        prev = pd.read_csv(NOMENCLATURE, sep="\t")
        mapping.update(dict(zip(prev["locus_tag"], prev["xyp"])))
    used = {int(v[3:]) for v in mapping.values() if v.startswith("Xyp") and v[3:].isdigit()}
    nxt = max(used | {5}) + 1
    for t in sorted(pds):
        if t not in mapping:
            mapping[t] = f"Xyp{nxt}"
            nxt += 1
    return mapping            # read-only here: the file is written by 02_plot_heatmaps.py, never changed by this script


# Targeting calls withdrawn after the predictions were repeated on the deposited Temecula1
# protein (Supplementary Table S2_rerun_predictions). XNP_pipeline.xlsx is the raw output of
# the pipeline and is deliberately left as it is, so the withdrawal lives here.
#
# GCF_001684415_01733 is Xyp5 / PD1055, the Slp lipoprotein. The protein the pipeline filtered
# begins at the internal Met67 of the deposited WP_027700741.1 (173 aa), which is the same
# reading frame read from its TTG initiation codon. The missing 66 residues are the signal
# peptide: on the full-length protein SignalP 6.0 calls Sec/SPII at 17-18 with probability
# 0.997 and WoLF PSORT says extracellular, and the chloroplast transit peptide that the
# truncated model produced disappears. Tagging it [TP] in the figure would show an artifact.
WITHDRAWN_TARGETING = {"GCF_001684415_01733"}


def load_candidates():
    x = pd.ExcelFile(XNP)
    c = x.parse("SB_hypothetical").drop_duplicates("gene_name")
    c = c[c["gene_name"].notna()].copy()
    c["PD"] = c["unified_annotation"].map(norm)
    nls = set(x.parse("NLS")["gene_name"].dropna())
    tp = set(x.parse("mTP_cTP")["gene_name"].dropna())
    c["targeting"] = c["gene_name"].map(
        lambda g: "" if g in WITHDRAWN_TARGETING else
                  "NLS" if g in nls and g not in tp else
                  "TP" if g in tp and g not in nls else
                  "NLS+TP" if g in nls else "")
    return c[c["PD"].notna()]


def sup(strain, letter):
    return f"{strain}$^{{\\mathrm{{{letter}}}}}$"


def grid(ax, data, xlabels, ylabels, cmap, vmin=None, vmax=None, title=""):
    im = ax.imshow(data, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, rotation=45, ha="right", rotation_mode="anchor", fontsize=FS_TICK)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=FS_TICK)
    ax.set_xticks(np.arange(-.5, len(xlabels), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ylabels), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title, fontsize=FS_TITLE, pad=6)
    return im


def main():
    for f in (XNP, CROSSREF, ABUND):
        if not f.exists():
            sys.exit(f"Not found: {f}  (run from the project root)")
    cand = load_candidates()
    xr = pd.read_csv(CROSSREF, sep="\t")
    xr["pd"] = xr["locus_tag_pd"].fillna(xr["locus_tag"])
    det = xr[(xr.detected == 1) & xr["pd"].astype(str).str.startswith("PD")].copy()
    abund = pd.read_csv(ABUND, sep="\t", index_col=0)
    ratio = pd.read_csv(RATIO, sep="\t", index_col=0)["log2FC_Fb7_vs_9a5c"] if RATIO.exists() else pd.Series(dtype=float)
    mods = pd.read_csv(MODULES, sep="\t", index_col=0)["module"] if MODULES.exists() else pd.Series(dtype=object)

    det["label"] = [f"{s} ({y:.0f})" if pd.notna(y) else s for s, y in det[["study", "year"]].values]
    sec_studies = sorted(set(det[det.kind.isin(SECRETOME_KINDS)]["label"]) - DROP_BINARY)
    tra_studies = sorted(set(det[~det.kind.isin(SECRETOME_KINDS)]["label"]))
    unknown = (set(sec_studies) | set(tra_studies)) - set(STUDY_COL)
    assert not unknown, f"studies without a strain/key letter: {unknown}"

    hits = {p: set(g["label"]) for p, g in det.groupby("pd")}
    cand["n_hits"] = cand["PD"].map(lambda t: len(hits.get(t, ())))
    sel = (cand[(cand["n_hits"] > 0) | cand["PD"].isin(XYPS)]
           .sort_values(["n_hits", "PD"], ascending=[False, True]).head(45))
    pds = list(sel["PD"])
    names = xyp_names(list(cand["PD"]))
    missing = [n for n in HIGHLIGHT if n not in {names[p] for p in pds}]
    print("rows:", len(pds), "| named Xyps missing from the rows:", missing or "none")

    ylab = [names[r["PD"]] + (f"  [{r['targeting']}]" if r["targeting"] else "") for _, r in sel.iterrows()]
    hl_rows = [i for i, t in enumerate(pds) if names.get(t) in HIGHLIGHT]

    A = np.array([[abund.loc[t, s] if (t in abund.index and s in abund.columns) else np.nan
                   for s in ABUND_STRAINS] for t in pds], dtype=float)
    S = np.array([[1 if st in hits.get(t, ()) else 0 for st in sec_studies] for t in pds])
    T = np.array([[1 if st in hits.get(t, ()) else 0 for st in tra_studies] for t in pds])
    R = np.array([[ratio.get(t, np.nan)] for t in pds], dtype=float)
    M = np.array([[MODULE_ORDER.index(mods[t]) if t in mods.index and mods[t] in MODULE_ORDER else np.nan]
                  for t in pds], dtype=float)

    n = len(pds)
    h = max(5.0, 0.27 * n + 2.6)
    fig = plt.figure(figsize=(15.5, h))
    top = 1 - 1.15 / h
    # blocks and gutters (relative widths): abundance | cb | gap | ratio | cb | WIDE gap | secretome | WIDE gap | RNA
    wr = [3, 0.5, 0.35, 1, 0.5, 0.9, len(sec_studies), 0.9, 1 + len(tra_studies)]
    gs = fig.add_gridspec(1, len(wr), width_ratios=wr, wspace=0.0, top=top, bottom=0.17, left=0.09, right=0.93)

    ax1 = fig.add_subplot(gs[0, 0])
    Aplot = np.log10(np.where(np.isnan(A), np.nan, np.maximum(A, 0.5)))
    cmap1 = matplotlib.colormaps["YlOrRd"].copy(); cmap1.set_bad(GREY_BAD)
    im1 = grid(ax1, Aplot, [sup(s, "a") for s in ABUND_STRAINS], ylab, cmap1,
               title="Relative abundance\n(log$_{10}$ per 10,000)")
    cax1 = fig.add_subplot(gs[0, 1]); cax1.axis("off")
    cb1 = fig.colorbar(im1, cax=cax1.inset_axes([0.15, 0.0, 0.35, 0.22]))
    ticks = [1, 10, 100, 700]
    cb1.set_ticks(np.log10(ticks)); cb1.set_ticklabels([str(t) for t in ticks]); cb1.ax.tick_params(labelsize=FS_TICK - 1)

    ax2 = fig.add_subplot(gs[0, 3])
    vmax = float(np.nanmax(np.abs(R))) if np.isfinite(R).any() else 1.0
    cmap2 = matplotlib.colormaps["PuOr"].copy(); cmap2.set_bad(GREY_BAD)
    im2 = grid(ax2, R, [sup("Fb7 / 9a5c", "b")], [""] * n, cmap2, -vmax, vmax, title="Abundance ratio\n(log$_{2}$)")
    ax2.set_yticks([])
    cax2 = fig.add_subplot(gs[0, 4]); cax2.axis("off")
    cb2 = fig.colorbar(im2, cax=cax2.inset_axes([0.15, 0.0, 0.35, 0.22]))
    cb2.ax.tick_params(labelsize=FS_TICK - 1)

    ax3 = fig.add_subplot(gs[0, 6])
    grid(ax3, S, [sup(*STUDY_COL[s]) for s in sec_studies], [""] * n, ListedColormap(["#f2f2f2", PROT]), 0, 1,
         title="Detected\n(secretome / vesicles)")
    ax3.set_yticks([])

    ax4 = fig.add_subplot(gs[0, 8])
    xl4 = [sup("Temecula1, 9a5c", "e")] + [sup(*STUDY_COL[s]) for s in tra_studies]
    grid(ax4, np.full((n, 1 + len(tra_studies)), np.nan), xl4, [""] * n, ListedColormap(["#f2f2f2", RNA]), 0, 1,
         title="Module / differentially expressed")
    ax4.set_yticks([])
    for i in range(n):
        ax4.add_patch(mp.Rectangle((-0.5, i - 0.5), 1, 1, color=MODULE_COLORS[MODULE_ORDER[int(M[i, 0])]]
                                   if np.isfinite(M[i, 0]) else GREY_BAD))
        for j in range(T.shape[1]):
            ax4.add_patch(mp.Rectangle((0.5 + j, i - 0.5), 1, 1, color=RNA if T[i, j] else "#f2f2f2"))
    ax4.set_xlim(-0.5, T.shape[1] + 0.5); ax4.set_ylim(n - 0.5, -0.5)
    ax4.legend(handles=[mp.Patch(facecolor=MODULE_COLORS[m], label=MODULE_NAME[m]) for m in MODULE_ORDER],
               loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=FS_TICK, frameon=False)

    # dashed box across every block on the five named Xyps; labels bold
    for ax, ncols in ((ax1, len(ABUND_STRAINS)), (ax2, 1), (ax3, len(sec_studies)), (ax4, 1 + len(tra_studies))):
        for r in hl_rows:
            ax.add_patch(mp.Rectangle((-0.5, r - 0.5), ncols, 1, fill=False, edgecolor="#1a1a1a", linewidth=1.5,
                                      linestyle=(0, (4, 2)), zorder=5, clip_on=False))
    for r in hl_rows:
        ax1.get_yticklabels()[r].set_fontweight("bold")

    # header bands: protein (ax1..ax3) and RNA (ax4)
    fig.canvas.draw()
    y = top + 0.72 / h
    for (a, b), col, txt in (((ax1, ax3), PROT, "Protein"), ((ax4, ax4), RNA, "RNA")):
        x0, x1 = a.get_position().x0, b.get_position().x1
        fig.add_artist(Line2D([x0, x1], [y, y], transform=fig.transFigure, color=col, lw=3.2, solid_capstyle="butt"))
        fig.text((x0 + x1) / 2, y + 0.006, txt, ha="center", va="bottom", fontsize=FS_BAND, fontweight="bold", color=col)

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(OUT / f"fig5B_heatmaps.{ext}", dpi=300, bbox_inches="tight")
    print(f"-> {OUT}/fig5B_heatmaps.svg / .png")

    KEY_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(KEY_OUT, "w", encoding="utf-8") as fh:
        fh.write("# Figure 5B -- column key for the legend (draft; confirm every citation before use)\n\n")
        fh.write("| letter | study | what the column is |\n|---|---|---|\n")
        for k, s, d in KEY:
            fh.write(f"| {k} | {s} | {d} |\n")
        fh.write("\nModules (WGCNA, Pierry 2026): " + "; ".join(f"{k} = {v}" for k, v in MODULE_TRAIT.items()) + ".\n")
        fh.write("\nColour: warm = protein-level evidence, cool = RNA-level evidence. Grey cell = no data / not detected. "
                 "Dashed box = the five named Xyps (Xyp1-Xyp5). Only candidates with a Temecula1/9a5c counterpart can appear.\n")
    print("->", KEY_OUT)


if __name__ == "__main__":
    main()
