#!/usr/bin/env python3
"""Candidate prioritisation score — which effector candidates most deserve bench work.

WHAT THIS IS AND IS NOT
-----------------------
It is a transparent summary of the evidence already collected, with the weighting written down.
It is NOT a discovery method and it does not validate anything. Two things would make it
worthless, and both are guarded against here:

1. CIRCULARITY. The weights below were fixed from stated reasoning BEFORE any ranking was
   computed, and are not tuned. If the five already-chosen Xyps land near the top, that is a weak
   sanity check and nothing more — they may well have been chosen using this same evidence, in
   which case agreement is guaranteed by construction and carries no information. A candidate
   landing somewhere unexpected is the more informative outcome.

2. EVIDENCE AVAILABILITY CONFOUNDED WITH CANDIDATE QUALITY. Only 89 of 421 candidates have a
   Temecula1/9a5c counterpart, so only they *can* carry proteomic or transcriptomic evidence. The
   other 332 are unmeasurable by those studies, not disproven by them. Collapsing both into one
   number would silently demote them. So there are two scores, reported side by side, and the
   corroboration score is NaN — never 0 — where it cannot be computed.

Outputs:
  qc/fig3/prioritisation.tsv        per-candidate components, both scores, ranks
  figures/fig3_prioritisation.{svg,png}   intrinsic vs corroboration, Xyps labelled
"""
import argparse
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

XNP = Path("effector_candidates_main_tables/XNP_pipeline.xlsx")
STRUCT = Path("qc/fig2/structural_features.tsv")
CROSSREF = Path("qc/fig2/crossref_long.tsv")
ABUND = Path("qc/fig2/omv_abundance_wide.tsv")
MODULES = Path("qc/fig2/wgcna_modules.tsv")
NOM = Path("data/xyp_nomenclature.tsv")
def _sel(name):
    """The selection-pressure tables live in the repo's own qc/; the rest of qc/ sits at the project root. Accept either cwd."""
    for base in (Path("qc/table_selection_pressure"), Path("xf-effectome-pangenome/qc/table_selection_pressure")):
        if (base / name).exists():
            return base / name
    return Path("qc/table_selection_pressure") / name


DNDS = _sel("dnds_extracted.tsv")
TAJIMA = _sel("tajimas_d_null_targets.tsv")
CONS = _sel("conservation_percentile.tsv")
OUT_TSV = Path("qc/fig3/prioritisation.tsv")

# Single source of truth for the five named candidates, shared with the selection-pressure
# scripts rather than transcribed again here.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "table_selection_pressure"))
try:
    from _tajima_core import XYPS as CORE_XYPS  # noqa: E402
except ImportError:                             # pipeline run without that folder present
    CORE_XYPS = {}
OUT_FIG = Path("figures/fig5C_prioritisation")     # was figures/fig3_prioritisation (kept untouched); now Figure 5C, no title
LABEL_OFFSET = {"Xyp2": (-4, 34), "Xyp3": (-26, -22)}
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')

# =================================================================================================
# WEIGHTS — FIXED IN ADVANCE. Do not tune these to make a particular candidate rank higher.
# =================================================================================================
W_INTRINSIC = {
    # The paper's central criterion: a protein that carries a host-organelle targeting signal is
    # what the whole funnel was built to find.
    "targeting":    0.30,
    # It has to leave the cell to act on a host. SecretomeP/SignalP confidence.
    "secretion":    0.20,
    # Present across the species is more likely to be a real, generally relevant gene than one
    # seen in a single genome, which may be annotation noise or a recent acquisition.
    "conservation": 0.15,
    # A low-confidence structure makes every downstream structural inference unreliable, and very
    # low pLDDT often flags disorder or a poor gene model.
    "structure":    0.15,
    # The paper claims novel families; a protein with no structural relative among the candidates
    # is the stronger version of that claim.
    "novelty":      0.10,
    # Elevated dN/dS is the classic signature of a protein under host-driven diversifying
    # selection. In this dataset it turned out to be almost entirely unmeasurable: the source
    # file's omega column was a copy of dS, and recomputing from dN and dS gives omega = 0 for
    # most genes because dN rounds away at four decimals. Those are returned as MISSING and set
    # to neutral, so the axis is close to a constant -- see `intrinsic_no_selection`, which is
    # the score without it, before giving this weight any interpretive load.
    "selection":    0.10,
}
W_CORROBORATION = {
    "proteomics":  0.40,   # independently detected protein — the strongest external evidence
    "abundance":   0.25,   # and detected abundantly rather than at trace level
    "coexpression": 0.20,  # belongs to a coherent transcriptional programme
    "regulation":  0.15,   # differentially expressed or part of a known regulon
}
assert abs(sum(W_INTRINSIC.values()) - 1) < 1e-9
assert abs(sum(W_CORROBORATION.values()) - 1) < 1e-9


def norm(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def scale(s):
    """Min-max to 0-1, preserving NaN."""
    s = pd.to_numeric(s, errors="coerce")
    lo, hi = s.min(), s.max()
    return (s - lo) / (hi - lo) if hi > lo else s * 0 + 0.5


def build():
    x = pd.ExcelFile(XNP)
    c = x.parse("SB_hypothetical").drop_duplicates("gene_name")
    c = c[c["gene_name"].notna()].copy()
    nls = set(x.parse("NLS")["gene_name"].dropna())
    tp = set(x.parse("mTP_cTP")["gene_name"].dropna())
    c["PD"] = c["unified_annotation"].map(norm)

    # structural_features.tsv is keyed on the collaboration's `unified_annotation` (PD#### where
    # one exists, otherwise the Prokka tag) — NOT on XNP's `gene_name`, which is always a Prokka
    # tag. Joining on gene_name silently lost every candidate carrying a PD identity, including
    # all five named Xyps, leaving them with a NaN score.
    st = pd.read_csv(STRUCT, sep="\t").drop_duplicates("gene_name").set_index("gene_name")
    c = c.join(st[["pLDDT", "structural_singleton", "community"]], on="unified_annotation")
    miss = c["pLDDT"].isna().sum()
    if miss:
        print(f"  WARNING: {miss} candidates have no structural features after the join")

    # ---------------- intrinsic ----------------
    both = c["gene_name"].isin(nls) & c["gene_name"].isin(tp)
    one = (c["gene_name"].isin(nls) | c["gene_name"].isin(tp)) & ~both
    c["targeting"] = np.where(both, 1.0, np.where(one, 0.75, 0.25))
    # `Secretion_Prediction` is NOT a single numeric column: for classically secreted proteins it
    # holds the SignalP cleavage site as text (" 20-21"), and for the rest the SecretomeP NN
    # score. Coercing it to a number silently drops every classically secreted candidate — which
    # is the stronger evidence of the two. Rebuild it from the underlying columns instead:
    # SignalP probability where there is a signal peptide, SecretomeP score otherwise, take the
    # better of the two.
    sp_prob = c["SignalP"].astype(str).str.extract(r"Pr:\s*([0-9.]+)")[0].astype(float)
    secp = pd.to_numeric(c["SecretomeP"], errors="coerce")
    c["secretion"] = pd.concat([sp_prob, secp], axis=1).max(axis=1).clip(0, 1)
    print(f"  secretion: {sp_prob.notna().sum()} from SignalP, "
          f"{(secp.notna() & sp_prob.isna()).sum()} from SecretomeP only, "
          f"{c['secretion'].isna().sum()} missing")
    iso = pd.to_numeric(c["No. isolates"], errors="coerce")
    c["conservation"] = np.where(c["pangenome_category"] == "core genome", 1.0,
                        np.where(c["pangenome_category"] == "singleton", 0.10,
                                 (iso / 103).clip(0, 1)))
    # Seven rows of structural_features.tsv carry pLDDT on a 0-1 scale instead of 0-100, and
    # dividing those by 100 again made a decent model look like the worst in the set: Xyp4
    # (PD1168, pLDDT 0.73) scored 0.0073 for structure and ranked 149th instead of 44th. The
    # anomaly is unambiguous in the data: the seven values lie below 1.0, there is nothing at all
    # between 1 and 20, and the lowest value above 1 is 28.5. A genuine mean pLDDT below 1 would
    # have to sit alone, 27 points under the next worst model in the set. Xyp4's Foldseek hit
    # (1fd9_A, TM 0.787) independently contradicts a near-zero-confidence model. Two of the seven
    # rescale to 17 and 23, which become the lowest in the file; both are unnamed candidates that
    # stay near the bottom of the ranking either way.
    plddt = pd.to_numeric(c["pLDDT"], errors="coerce")
    on_unit_scale = plddt.notna() & (plddt <= 1.0)
    if on_unit_scale.any():
        print(f"  pLDDT: rescaling {int(on_unit_scale.sum())} value(s) given on a 0-1 scale: "
              f"{sorted(plddt[on_unit_scale].round(2).tolist())}")
        plddt = plddt.where(~on_unit_scale, plddt * 100)
    assert not (plddt.notna() & (plddt <= 1.0)).any(), \
        "a pLDDT still on the 0-1 scale survived rescaling"
    c["structure"] = (plddt / 100).clip(0, 1)
    c["novelty"] = np.where(c["structural_singleton"] == 1, 1.0, 0.3)
    omega = load_omega(c)
    c["selection_missing"] = omega.isna()
    c["selection"] = scale(omega).fillna(0.5)     # neutral where unknown, and flagged
    c = attach_selection_context(c)

    c["intrinsic"] = sum(c[k] * w for k, w in W_INTRINSIC.items())

    # The same score with the selection axis removed and the remaining weights renormalised.
    # With omega usable for only a handful of candidates, the axis is near-constant and mostly
    # adds a uniform 0.5 * 0.10; this column is what shows whether it moves the ranking at all,
    # which is a question the reader deserves answered rather than assumed.
    w_no = {k: v for k, v in W_INTRINSIC.items() if k != "selection"}
    tot = sum(w_no.values())
    c["intrinsic_no_selection"] = sum(c[k] * (w / tot) for k, w in w_no.items())
    moved = (c["intrinsic"].rank(ascending=False)
             - c["intrinsic_no_selection"].rank(ascending=False)).abs()
    rho = c["intrinsic"].corr(c["intrinsic_no_selection"], method="spearman")
    print(f"  dropping the selection axis: Spearman rho = {rho:.4f}, "
          f"largest rank change {moved.max():.0f} place(s), "
          f"{int((moved > 5).sum())} candidate(s) move more than 5 places")

    # ---------------- corroboration (only where measurable) ----------------
    xr = pd.read_csv(CROSSREF, sep="\t")
    xr["pd"] = xr["locus_tag_pd"].fillna(xr["locus_tag"])
    det = xr[(xr.detected == 1) & xr["pd"].astype(str).str.startswith("PD")]
    prot = det[det.kind.isin({"secretome", "extracellular_vesicles"})].groupby("pd")["study"].nunique()
    regu = det[~det.kind.isin({"secretome", "extracellular_vesicles"})].groupby("pd")["study"].nunique()
    ab = pd.read_csv(ABUND, sep="\t", index_col=0).mean(axis=1)
    mods = pd.read_csv(MODULES, sep="\t", index_col=0)["module"]

    measurable = c["PD"].notna()
    c["proteomics"] = np.where(measurable, c["PD"].map(prot).fillna(0).clip(0, 3) / 3, np.nan)
    c["abundance"] = np.where(measurable, scale(c["PD"].map(np.log1p(ab))).fillna(0), np.nan)
    c["coexpression"] = np.where(measurable, c["PD"].map(lambda t: 1.0 if t in mods.index else 0.0),
                                 np.nan)
    c["regulation"] = np.where(measurable, c["PD"].map(regu).fillna(0).clip(0, 2) / 2, np.nan)
    c["corroboration"] = sum(c[k] * w for k, w in W_CORROBORATION.items())
    c.loc[~measurable, "corroboration"] = np.nan

    # The five named candidates are known constants and live in exactly one place,
    # _tajima_core.XYPS. They are used as the floor so that the figure can never silently lose
    # its most important annotation: `data/xyp_nomenclature.tsv` is gitignored (it is the key
    # that undoes the anonymisation), so it does not travel with the repo, and when it is absent
    # the old code produced an unlabelled figure and an empty "where the five landed" table with
    # no warning at all.
    names = dict(CORE_XYPS)
    if NOM.exists():
        extra = pd.read_csv(NOM, sep="\t").set_index("locus_tag")["xyp"].to_dict()
        names.update(extra)
        print(f"  nomenclature: {len(extra)} entries from {NOM}")
    else:
        print(f"  NOTE: {NOM} not found (it is gitignored, so it does not travel with the repo).")
        print(f"        Falling back to the {len(names)} core names compiled into the pipeline, "
              f"so Xyp1-Xyp5\n        are still labelled and circled. Any FURTHER Xyp names live "
              f"only in that file —\n        copy it across if the figure should carry them too.")
    c["xyp"] = c["PD"].map(names)
    n_named = int(c["xyp"].notna().sum())
    if n_named == 0:
        print("  WARNING: not one candidate matched a name. The PD column is probably empty or "
              "in a\n  different format — the figure will have no highlighted candidates at all.")
    c["label"] = c["xyp"].fillna(c["gene_name"])
    return c, measurable


def load_omega(c):
    """dN/dS for each candidate, from the re-extracted codeml output rather than the spreadsheet.

    The spreadsheet column `omega (dN/dS)` is the corrupt one: it holds a verbatim copy of dS
    (groL reads 2.94 where the real ratio is 0.078). Script 06 recomputes omega from dN and dS
    and marks what is not a measurement, and this reads that instead.

    Two kinds of row are deliberately returned as MISSING rather than as a number:
      * `omega_reliable == False`  — dS saturated at codeml's 99 sentinel, dS pinned at the 0.001
        floor, the cluster holding too few sequences, or the original run recording an error.
      * `omega_zero_dN == True`    — dN rounds to 0.0000 at the four decimals the file reports, so
        omega = 0 is a lower bound. Feeding it in as a measured zero would place a gene at the
        bottom of the selection axis on the strength of a rounding artefact.
    """
    if not DNDS.exists():
        print(f"  selection: {DNDS} not found — falling back to the spreadsheet column, which is "
              f"known to be corrupt. Run 06_extract_dnds.py.")
        return pd.to_numeric(c.get("omega (dN/dS)"), errors="coerce")

    d = pd.read_csv(DNDS, sep="\t").copy()

    # Blank the values that are not measurements BEFORE building the lookup, so a gene can never
    # pick one up through a second key.
    usable = pd.Series(True, index=d.index)
    if "omega_reliable" in d:
        usable &= d["omega_reliable"].fillna(False).astype(bool)
    if "omega_zero_dN" in d:
        usable &= ~d["omega_zero_dN"].fillna(False).astype(bool)
    d["omega"] = d["omega"].where(usable)

    # Build the lookup from every column that can identify a gene, dropping blanks and
    # duplicates. `locus_tag` exists but is populated only for the five bridged candidates, so
    # indexing on it alone gave an index of ~3000 NaNs — pandas then refused the join outright
    # ("Reindexing only valid with uniquely valued Index objects"), which is the right thing for
    # it to do and the reason this is built explicitly rather than with set_index.
    lookup = {}
    for key in ("locus_tag", "gene"):
        if key not in d:
            continue
        for k, v in zip(d[key], d["omega"]):
            if pd.isna(k):
                continue
            k = str(k).strip()
            if k and k not in lookup:
                lookup[k] = v
    out = c["PD"].map(lookup)
    n_have = int(out.notna().sum())
    print(f"  selection: omega usable for {n_have}/{len(c)} candidates "
          f"({n_have / max(len(c), 1):.1%})")
    if n_have < 0.1 * len(c):
        print("    Almost nothing survives the reliability filters, so this axis is close to a")
        print("    constant and contributes almost no ranking information. The `_no_selection`")
        print("    columns below show the score without it — compare them before citing it.")
    return out


def attach_selection_context(c):
    """Carry Tajima's D and the conservation percentile as REPORTED columns, not scored ones.

    Tajima's D is deliberately given no weight. It is not a directional measure of candidate
    quality: a high D is not 'better', and reading it as such is exactly the error the whole
    selection-pressure analysis was rebuilt to avoid. The only defensible use would be outlier
    status against the core genome of the same clade, and no candidate is an outlier. So D is
    attached for the reader and for the info-cards, and left out of the arithmetic.

    The conservation percentile is attached on the same terms. Whether it earns a weight depends
    on what 08 found; if the candidates are not unusually conserved, weighting it would reward
    noise.
    """
    for path, cols, pref in ((TAJIMA, ["tajimas_D", "percentile"], "tajima"),
                             (CONS, ["percentile_conservation"], "cons")):
        if not Path(path).exists():
            print(f"  context: {path} not found — skipped")
            continue
        t = pd.read_csv(path, sep="\t")
        if "clade" not in t:
            continue
        for clade in ["fastidiosa", "multiplex", "pauca"]:
            s = t[t.clade == clade]
            for col in cols:
                if col not in s:
                    continue
                # Built as a plain dict, dropping blank keys and keeping the first of any
                # duplicate, for the same reason as in load_omega: an index carrying NaNs or
                # repeats makes pandas refuse the join rather than silently mis-join, and the
                # fix belongs here rather than in a try/except.
                m = {}
                for k, v in zip(s["gene"], s[col]):
                    if pd.isna(k):
                        continue
                    k = str(k).strip()
                    if k and k not in m:
                        m[k] = v
                c[f"{pref}_{col}_{clade}"] = c["PD"].map(m)
    return c


def sensitivity(c, n=2000, seed=0):
    """How much does the ranking depend on the exact weights?

    Each run re-draws the intrinsic weights from a Dirichlet centred on the declared values
    (concentration 20 -> moderate perturbation, roughly +/-40% on each weight) and records how
    often each candidate stays in the top 20. A top that survives reshuffling is a top you can
    act on; one that does not is the score telling you the evidence does not separate these
    candidates, which is itself an answer.
    """
    rng = np.random.default_rng(seed)
    keys = list(W_INTRINSIC)
    base = np.array([W_INTRINSIC[k] for k in keys])
    X = c[keys].to_numpy(dtype=float)
    hits = np.zeros(len(c))
    ref = np.argsort(-(X @ base))
    taus = []
    for _ in range(n):
        w = rng.dirichlet(base * 20)
        s = X @ w
        top = np.argsort(-s)[:20]
        hits[top] += 1
        taus.append(pd.Series(s).corr(pd.Series(X @ base), method="spearman"))
    return hits / n, float(np.mean(taus)), ref


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--top", type=int, default=20)
    a = p.parse_args()
    for f in (XNP, STRUCT, CROSSREF, ABUND, MODULES):
        if not f.exists():
            sys.exit(f"Not found: {f}")

    print("WEIGHTS (declared in advance, not tuned)")
    for name, W in (("intrinsic", W_INTRINSIC), ("corroboration", W_CORROBORATION)):
        print(f"  {name}: " + ", ".join(f"{k}={v}" for k, v in W.items()))

    c, measurable = build()
    print(f"\nCandidates: {len(c)} | measurable for corroboration: {measurable.sum()} "
          f"| dN/dS missing (set neutral): {c['selection_missing'].sum()}")

    stab, tau, _ = sensitivity(c)
    c["top20_stability"] = stab
    print(f"\nSensitivity: mean Spearman between perturbed and declared ranking = {tau:.3f}")

    c = c.sort_values("intrinsic", ascending=False).reset_index(drop=True)
    c["rank_intrinsic"] = np.arange(1, len(c) + 1)
    c["rank_corroboration"] = c["corroboration"].rank(ascending=False, method="min")

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    cols = (["label", "xyp", "gene_name", "PD", "intrinsic", "intrinsic_no_selection",
             "rank_intrinsic", "corroboration", "rank_corroboration", "top20_stability"]
            + list(W_INTRINSIC) + list(W_CORROBORATION)
            + ["pangenome_category", "selection_missing"])
    # Tajima's D and the conservation percentile travel in the output as reported context, never
    # as scored axes — they are attached per clade by attach_selection_context().
    cols += [k for k in c.columns if k.startswith(("tajima_", "cons_"))]
    c[[k for k in cols if k in c]].to_csv(OUT_TSV, sep="\t", index=False)

    print(f"\nTOP {a.top} BY INTRINSIC SCORE")
    show = ["rank_intrinsic", "label", "intrinsic", "corroboration", "top20_stability",
            "targeting", "conservation", "structure"]
    print(c.head(a.top)[show].to_string(index=False, float_format=lambda v: f"{v:.2f}"))

    print("\nWHERE THE FIVE NAMED CANDIDATES LANDED (not tuned for)")
    core = c[c["xyp"].isin({"Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"})]
    if core.empty:
        print("  NONE of the five could be located among the 421 candidates. That is a mapping")
        print("  failure, not a result: they are in the candidate set by construction. Check the")
        print("  PD column against the nomenclature before reading anything else in this run.")
    else:
        print(core[show].sort_values("rank_intrinsic")
              .to_string(index=False, float_format=lambda v: f"{v:.2f}"))
        absent = sorted({"Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"} - set(core["xyp"]))
        if absent:
            print(f"  not located: {', '.join(absent)} — check their PD identifiers.")

    # ---------------- figure ----------------
    fig, ax = plt.subplots(figsize=(9, 7))
    m = c["corroboration"].notna()
    ax.scatter(c.loc[~m, "intrinsic"], np.full((~m).sum(), -0.04), s=14, c="#bbbbbb",
               marker="|", label=f"not measurable ({(~m).sum()})")
    sc = ax.scatter(c.loc[m, "intrinsic"], c.loc[m, "corroboration"], s=26,
                    c=c.loc[m, "top20_stability"], cmap="viridis", vmin=0, vmax=1,
                    edgecolor="white", linewidth=0.4, label=f"measurable ({m.sum()})")
    # The named candidates get a ring and a label. Drawn last so nothing overplots them, with a
    # white halo on the label so it stays readable over the dense cloud.
    for _, r in core.sort_values("intrinsic").iterrows():
        y = r["corroboration"] if pd.notna(r["corroboration"]) else -0.04
        ax.scatter([r["intrinsic"]], [y], s=150, facecolor="none", edgecolor="#d62728",
                   linewidth=2.0, zorder=10)
        # Xyp2 and Xyp3 sit almost on top of each other (intrinsic 0.85, corroboration 0.28): their labels are
        # pushed apart with a leader line, Xyp3 down-left, Xyp2 up-right.
        dx, dy = LABEL_OFFSET.get(r["xyp"], (9, 7))
        ax.annotate(r["xyp"], (r["intrinsic"], y), fontsize=10, fontweight="bold",
                    color="#d62728", xytext=(dx, dy), textcoords="offset points", zorder=11,
                    ha="right" if dx < -10 else "center" if r["xyp"] in LABEL_OFFSET and dx <= 0 else "left",
                    bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.85),
                    arrowprops=dict(arrowstyle="-", color="#d62728", lw=0.9, shrinkA=0, shrinkB=9)
                    if r["xyp"] in LABEL_OFFSET else None)
    if not core.empty:
        ax.scatter([], [], s=150, facecolor="none", edgecolor="#d62728", linewidth=2.0,
                   label=f"named candidate ({len(core)})")
    cb = fig.colorbar(sc, ax=ax); cb.set_label("rank stability (fraction of perturbed\n"
                                               "weightings keeping it in the top 20)", fontsize=8)
    ax.set_xlabel("Intrinsic score — all 421 candidates, comparable")
    ax.set_ylabel("Corroboration score — only where measurable")
    ax.axhline(-0.02, color="#dddddd", lw=0.8)
    ax.text(ax.get_xlim()[0], -0.055, "candidates with no Temecula1/9a5c counterpart: "
            "corroboration cannot be computed, not zero", fontsize=7, style="italic", va="top")
    ax.legend(fontsize=8, loc="upper left", frameon=False)
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(f"{OUT_FIG}.{ext}", dpi=300, bbox_inches="tight")
    print(f"\n-> {OUT_TSV}\n-> {OUT_FIG}.{{svg,png}}")


if __name__ == "__main__":
    main()
