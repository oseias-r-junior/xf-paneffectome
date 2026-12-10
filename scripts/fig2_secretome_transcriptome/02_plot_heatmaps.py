#!/usr/bin/env python3
"""Figure 2B — the two cross-reference heatmaps.

PANEL 1 (secretome / extracellular vesicles)
  Two column blocks side by side, deliberately NOT merged into one colour scale:
    - abundance: the TPM-like Scaffold Score share in Temecula1, 9a5c and Fb7 (05_omv_abundance.py)
    - detection: presence/absence in the other published proteomics datasets
  Mixing a continuous quantity and a binary call under one legend would imply the binary columns
  carry magnitude information they do not have. Separate blocks, separate legends.

PANEL 2 (transcriptome)
  Binary: differential expression (Chen 2019, q < 0.05) and rpfF regulon membership.

ROW SELECTION (--rows)
  detected  (default) candidates with at least one detection anywhere, plus the Xyps regardless
  mappable            all candidates carrying a PD identity — includes empty rows
  xyps                the five priority candidates only

Rows are ordered by how many datasets detect them, so the best-supported candidates sit on top.

Inputs (run 04_build_crossref_table.py and 05_omv_abundance.py first):
  qc/fig2/crossref_long.tsv
  qc/fig2/omv_abundance_wide.tsv
"""
import argparse
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import matplotlib
import matplotlib.patches
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

XNP = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
CROSSREF = Path("qc/fig2/crossref_long.tsv")
ABUND = Path("qc/fig2/omv_abundance_wide.tsv")
OUT = Path("figures")
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')

# The five named candidates, now all confirmed.
XYPS = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3",
        "PD1168": "Xyp4", "PD1055": "Xyp5"}
HIGHLIGHT = {"Xyp2", "Xyp5"}          # the two with confirmed mutants
NOMENCLATURE = Path("data/xyp_nomenclature.tsv")
SECRETOME_KINDS = {"secretome", "extracellular_vesicles"}
ABUND_STRAINS = ["Temecula1", "9a5c", "Fb7"]
RATIO = Path("qc/fig2/desouza2020_strain_ratio.tsv")      # de Souza 2020, log2FC Fb7/9a5c
MODULES = Path("qc/fig2/wgcna_modules.tsv")               # Pierry 2026 WGCNA co-expression modules

# Module -> trait, from the module-eigengene correlations computed on the Pierry 2026 data:
#   darkgrey  Temecula1-associated (r = +0.55 to Temecula1, -0.55 to 9a5c)
#   dimgrey   9a5c-associated      (r = +0.38 to 9a5c)
#   silver    early exponential    (r = +0.67 to the early timepoint)
MODULE_COLORS = {"darkgrey": "#5e4fa2", "dimgrey": "#66c2a5", "silver": "#fdae61"}
MODULE_LABEL = {"darkgrey": "Temecula1-assoc.", "dimgrey": "9a5c-assoc.", "silver": "early exp."}

# A cross-strain TPM comparison (9a5c vs Temecula1, Tables S13/S14) was tested and dropped: the
# candidates' median log2(9a5c/Temecula1) is 0.05 against 0.14 for all genes, Mann-Whitney
# p = 0.91, and the five Xyps scatter from -0.71 to +0.50 with no consistent direction. Such
# ratios are confounded anyway — TPM is normalised within each strain's own transcriptome, and
# the two strains differ in gene content.

# Feitosa-Junior 2019 IS the abundance panel — the same OMV dataset, quantified. Showing it again
# as a binary column would present one experiment as two independent lines of evidence.
DROP_BINARY = {"Feitosa-Junior (2019)", "de Souza (2020)"}


def norm(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def xyp_names(pds):
    """Map every candidate locus tag to an Xyp name, persisting the assignment.

    The five characterised candidates keep their established numbers; everything else is numbered
    from Xyp6 upward in locus-tag order. The mapping is written to data/xyp_nomenclature.tsv and
    reused on every later run, because a name that shifts between figures is worse than no name at
    all — Xyp7 in Figure 2 must be Xyp7 in Figure 4.

    NOTE ON DISCLOSURE: this renaming only withholds the locus tags if the mapping file itself
    stays out of any public repository. Keep data/xyp_nomenclature.tsv in the private working
    copy; it is listed in .gitignore for the public mirror.
    """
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
    NOMENCLATURE.parent.mkdir(parents=True, exist_ok=True)
    (pd.DataFrame({"locus_tag": list(mapping), "xyp": list(mapping.values())})
       .sort_values("locus_tag").to_csv(NOMENCLATURE, sep="\t", index=False))
    return mapping


def load_candidates():
    x = pd.ExcelFile(XNP)
    c = x.parse("SB_hypothetical").drop_duplicates("gene_name")
    c = c[c["gene_name"].notna()].copy()
    c["PD"] = c["unified_annotation"].map(norm)
    nls = set(x.parse("NLS")["gene_name"].dropna())
    tp = set(x.parse("mTP_cTP")["gene_name"].dropna())
    c["targeting"] = c["gene_name"].map(
        lambda g: "NLS" if g in nls and g not in tp else
                  "TP" if g in tp and g not in nls else
                  "NLS+TP" if g in nls else "")
    return c[c["PD"].notna()]


def grid(ax, data, xlabels, ylabels, cmap, vmin=None, vmax=None, title="", cbar_label=None):
    im = ax.imshow(data, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax,
                   interpolation="nearest")
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=7.5)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=7)
    ax.set_xticks(np.arange(-.5, len(xlabels), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ylabels), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title, fontsize=9.5, pad=8)
    return im


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rows", choices=["detected", "mappable", "xyps"], default="detected")
    p.add_argument("--max-rows", type=int, default=45)
    p.add_argument("--abundance-scale", choices=["log", "linear"], default="log",
                   help="Abundance spans ~2 orders of magnitude (PD0540 reaches 695 per 10,000 "
                        "in Fb7 while most candidates sit below 40), so on a linear scale one "
                        "protein saturates the colormap and everything else reads as empty. "
                        "Log is the default; say so in the legend.")
    a = p.parse_args()

    for f in (XNP, CROSSREF, ABUND):
        if not f.exists():
            sys.exit(f"Not found: {f}\nRun 04_build_crossref_table.py and 05_omv_abundance.py first.")

    cand = load_candidates()
    xr = pd.read_csv(CROSSREF, sep="\t")
    xr["pd"] = xr["locus_tag_pd"].fillna(xr["locus_tag"])
    det = xr[(xr.detected == 1) & xr["pd"].astype(str).str.startswith("PD")]
    abund = pd.read_csv(ABUND, sep="\t", index_col=0)
    ratio = (pd.read_csv(RATIO, sep="\t", index_col=0)["log2FC_Fb7_vs_9a5c"]
             if RATIO.exists() else pd.Series(dtype=float))
    mods = (pd.read_csv(MODULES, sep="\t", index_col=0)["module"]
            if MODULES.exists() else pd.Series(dtype=object))
    print(f"  de Souza strain ratios: {len(ratio)} | WGCNA modules: {len(mods)}")

    sec_studies = sorted({f"{s} ({y:.0f})" if pd.notna(y) else s
                          for s, y in det[det.kind.isin(SECRETOME_KINDS)][["study", "year"]].values}
                         - DROP_BINARY)
    tra_studies = sorted({f"{s} ({y:.0f})" if pd.notna(y) else s
                          for s, y in det[~det.kind.isin(SECRETOME_KINDS)][["study", "year"]].values})
    det["label"] = [f"{s} ({y:.0f})" if pd.notna(y) else s
                    for s, y in det[["study", "year"]].values]

    hits = {pd_: set(g["label"]) for pd_, g in det.groupby("pd")}
    cand = cand.copy()
    cand["n_hits"] = cand["PD"].map(lambda t: len(hits.get(t, ())))

    if a.rows == "xyps":
        sel = cand[cand["PD"].isin(XYPS)]
    elif a.rows == "mappable":
        sel = cand
    else:
        sel = cand[(cand["n_hits"] > 0) | cand["PD"].isin(XYPS)]
    sel = sel.sort_values(["n_hits", "PD"], ascending=[False, True]).head(a.max_rows)
    print(f"Rows: {len(sel)} ({a.rows}); candidates with >=1 detection: {(cand.n_hits>0).sum()}"
          f" of {len(cand)} mappable")

    pds = list(sel["PD"])
    names = xyp_names(list(cand["PD"]))      # stable across all figures
    print(f"Nomenclature: {len(names)} locus tags -> Xyp names ({NOMENCLATURE})")

    def rowlabel(r):
        base = names[r["PD"]]
        return f"{base}  [{r['targeting']}]" if r["targeting"] else base
    ylab = [rowlabel(r) for _, r in sel.iterrows()]
    hl_rows = [i for i, t in enumerate(pds) if names.get(t) in HIGHLIGHT]

    A = np.array([[abund.loc[t, s] if (t in abund.index and s in abund.columns) else np.nan
                   for s in ABUND_STRAINS] for t in pds], dtype=float)
    S = np.array([[1 if st in hits.get(t, ()) else 0 for st in sec_studies] for t in pds])
    T = np.array([[1 if st in hits.get(t, ()) else 0 for st in tra_studies] for t in pds])
    R = np.array([[ratio.get(t, np.nan)] for t in pds], dtype=float)
    mod_list = list(MODULE_COLORS)
    M = np.array([[mod_list.index(mods[t]) if t in mods.index and mods[t] in mod_list else np.nan]
                  for t in pds], dtype=float)

    binary = ListedColormap(["#f2f2f2", "#2a6f97"])
    h = max(4.5, 0.26 * len(pds) + 2.2)
    fig = plt.figure(figsize=(13, h))
    # Two conceptual heatmaps, each made of a quantitative block next to its binary block.
    # Tight spacing inside a pair, wide spacing between the pairs.
    gs = fig.add_gridspec(1, 4,
                          width_ratios=[len(ABUND_STRAINS), 1, max(len(sec_studies), 1),
                                        1 + max(len(tra_studies), 1)],
                          wspace=0.14)

    ax1 = fig.add_subplot(gs[0, 0])
    if a.abundance_scale == "log":
        Aplot = np.log10(np.where(np.isnan(A), np.nan, np.maximum(A, 0.5)))
        unit = "log₁₀ (per 10,000)"
    else:
        Aplot, unit = A, "per 10,000"
    cmap = matplotlib.colormaps["YlOrRd"].copy()
    # Light grey, not white: a blank cell here means "not detected in all three strains", which is
    # an absence of measurement, not a zero. Grey reads as a cell with no data; white reads as
    # background and makes the panel look unfinished.
    cmap.set_bad("#e8e8e8")
    im1 = grid(ax1, Aplot, ABUND_STRAINS, ylab, cmap,
               title=f"Relative abundance\n({unit})")
    cb = fig.colorbar(im1, ax=ax1, fraction=0.05, pad=0.02)
    cb.set_label(f"Scaffold Score share, {unit}", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)
    if a.abundance_scale == "log":
        ticks = [1, 10, 100, 700]
        cb.set_ticks(np.log10(ticks)); cb.set_ticklabels([str(t) for t in ticks])

    # de Souza 2020 compared 9a5c with Fb7, so a signed ratio carries more than a tick: which
    # strain the protein is more abundant in, and by how much. Diverging scale, symmetric about 0.
    ax2 = fig.add_subplot(gs[0, 1])
    vmax = float(np.nanmax(np.abs(R))) if np.isfinite(R).any() else 1.0
    cmapR = matplotlib.colormaps["PuOr"].copy(); cmapR.set_bad("#e8e8e8")
    imR = grid(ax2, R, ["Fb7 / 9a5c"], [""] * len(pds), cmapR, -vmax, vmax,
               title="de Souza 2020\n(log\u2082 ratio)")
    ax2.set_yticks([])
    cbR = fig.colorbar(imR, ax=ax2, fraction=0.08, pad=0.04)
    cbR.set_label("\u2190 9a5c      Fb7 \u2192", fontsize=7.5); cbR.ax.tick_params(labelsize=7)

    ax3 = fig.add_subplot(gs[0, 2])
    grid(ax3, S, sec_studies, [""] * len(pds), binary, 0, 1,
         title="Secretome / vesicles\n(detected)")
    ax3.set_yticks([])

    # Transcriptome block: WGCNA module membership next to the binary DE/regulon calls.
    ax4 = fig.add_subplot(gs[0, 3])
    TM = np.hstack([M, T.astype(float)])
    xlab = ["WGCNA module"] + tra_studies
    grid(ax4, np.full_like(TM, np.nan), xlab, [""] * len(pds), binary, 0, 1,
         title="Transcriptome\n(co-expression module / DE)")
    ax4.set_yticks([])
    for i in range(len(pds)):
        if np.isfinite(M[i, 0]):
            ax4.add_patch(matplotlib.patches.Rectangle(
                (-0.5, i - 0.5), 1, 1, color=list(MODULE_COLORS.values())[int(M[i, 0])]))
        else:
            ax4.add_patch(matplotlib.patches.Rectangle((-0.5, i - 0.5), 1, 1, color="#e8e8e8"))
        for j in range(T.shape[1]):
            ax4.add_patch(matplotlib.patches.Rectangle(
                (0.5 + j, i - 0.5), 1, 1, color="#2a6f97" if T[i, j] else "#f2f2f2"))
    ax4.set_xlim(-0.5, TM.shape[1] - 0.5); ax4.set_ylim(len(pds) - 0.5, -0.5)
    handles = [matplotlib.patches.Patch(facecolor=c, label=f"{m} \u2014 {MODULE_LABEL[m]}")
               for m, c in MODULE_COLORS.items()]
    ax4.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
               fontsize=7, frameon=False, title="Module", title_fontsize=7.5)

    # Dashed outline across every panel on the two candidates with confirmed mutants, so the eye
    # follows them through all three datasets at once.
    for ax, ncols in ((ax1, len(ABUND_STRAINS)), (ax2, 1), (ax3, len(sec_studies)),
                      (ax4, 1 + len(tra_studies))):
        if not ncols:
            continue
        for r in hl_rows:
            ax.add_patch(matplotlib.patches.Rectangle(
                (-0.5, r - 0.5), ncols, 1, fill=False, edgecolor="#1a1a1a",
                linewidth=1.4, linestyle=(0, (4, 2)), zorder=5, clip_on=False))
    for r in hl_rows:
        ax1.get_yticklabels()[r].set_fontweight("bold")

    fig.suptitle("Figure 2B — published evidence for the candidate effectors", fontsize=12, y=0.99)
    fig.text(0.5, 0.005,
             "Grey = not detected. Abundance is semi-quantitative (spectral counting) and is "
             "independent of the binary panels, which carry no magnitude information. "
             f"Dashed outline: the two candidates with confirmed deletion mutants. Only candidates with a reference counterpart can appear "
             f"({len(cand)} of 421); the rest are absent from the strains assayed.",
             ha="center", fontsize=7.5, style="italic", wrap=True)

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(OUT / f"fig2_panelB_heatmaps.{ext}", dpi=300, bbox_inches="tight")
    print(f"-> {OUT}/fig2_panelB_heatmaps.{{svg,png}}")

    print("\nXyp rows:")
    for t, n in XYPS.items():
        where = sorted(hits.get(t, ()))
        ab = (f"  abundance " + ", ".join(
            f"{s}={abund.loc[t, s]:.0f}" for s in ABUND_STRAINS
            if t in abund.index and s in abund.columns)) if t in abund.index else ""
        print(f"  {n:<8s} {', '.join(where) if where else 'no detection'}{ab}")


if __name__ == "__main__":
    main()
