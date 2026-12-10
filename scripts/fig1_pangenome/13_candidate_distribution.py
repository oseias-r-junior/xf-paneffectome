#!/usr/bin/env python3
"""Where do the 421 candidates sit in the pangenome, and do they track subspecies (or host)?

A. CATEGORY. core / accessory / singleton among the candidates, against two nulls:
     - all other families, and
     - other HYPOTHETICAL families. This is the fair one: 69 % of the pangenome (2,952 of 4,289 families)
       is annotated "hypothetical protein" and such genes are mostly accessory whatever their function,
       so "candidates are accessory" proves nothing until it is compared with hypothetical proteins.
   Length-stratified (Cochran-Mantel-Haenszel, 5 length bins) as well, because small genes are also
   disproportionately accessory.

B. SUBSPECIES (and optionally HOST). For every family, the normalised mutual information between
   presence/absence and the label:  NMI = I(presence ; label) / H(label), i.e. the share of the label's
   uncertainty explained by presence. Candidates are compared with PREVALENCE-MATCHED hypothetical
   families (stratified permutation of the candidate flag within prevalence bins, 10,000 permutations).
   Matching on prevalence is what keeps the test honest: any gene present in half the strains has a
   structured pattern simply because the strains are structured, and the background shares that
   structure. Only an excess over matched background counts.
   Labels: data/strain_subspecies.tsv (71 of 103 strains assigned). Host: data/strain_metadata.tsv, if it
   exists (produced by 14_fetch_biosample_metadata.py); hosts with < 5 strains are dropped.

CAVEATS written into the output: strains are clonal and unevenly sampled, so even matched tests treat
strains as independent and are anti-conservative; read p-values as a ranking of evidence, not as exact.

Run from the project root `paper_pan_effectome` (laptop/WSL):
    python xf-effectome-pangenome/scripts/fig1_pangenome/13_candidate_distribution.py
Needs pandas, openpyxl, numpy. Outputs: results/fig1/family_distribution.tsv (+ printed summary).
"""
import argparse
import math
import os
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import bh, cmh_tables, fisher_two_sided, odds_ratio  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO.parent
CATS = ["core genome", "accessory genome", "singleton"]
ROARY_META_COLS = 14
SUBSP_KEEP = {"fastidiosa", "multiplex", "pauca"}


def find(*cands):
    for c in cands:
        if c and Path(c).exists():
            return Path(c)
    sys.exit(f"none of these exist: {cands}")


def entropy(counts):
    n = sum(counts)
    return -sum(c / n * math.log(c / n) for c in counts if c) if n else 0.0


def nmi_matrix(pres, labels):
    """NMI (share of label entropy explained) for each row of a 0/1 matrix, vectorised over rows."""
    labs = sorted(set(labels))
    y = np.array([labs.index(l) for l in labels])
    n = pres.shape[1]
    hy = entropy([int((y == k).sum()) for k in range(len(labs))])
    out = np.zeros(pres.shape[0])
    for i in range(pres.shape[0]):
        x = pres[i]
        h_cond = 0.0
        for v in (0, 1):
            m = x == v
            nv = int(m.sum())
            if nv:
                h_cond += nv / n * entropy([int(((y == k) & m).sum()) for k in range(len(labs))])
        out[i] = (hy - h_cond) / hy if hy else 0.0
    return out


def strata_permutation(values, is_cand, strata, n_perm=10000, seed=20261028):
    """Stratified permutation test of mean(values | candidate) - mean(values | background).
    Labels are shuffled within each stratum, so prevalence structure is held fixed."""
    rng = np.random.default_rng(seed)
    idx = {s: np.where(strata == s)[0] for s in np.unique(strata)}
    keep = {s: i for s, i in idx.items() if is_cand[i].any() and (~is_cand[i]).any()}
    n_c = {s: int(is_cand[i].sum()) for s, i in keep.items()}
    obs = sum(values[i][is_cand[i]].sum() - n_c[s] * values[i][~is_cand[i]].mean() for s, i in keep.items())
    total_c = sum(n_c.values())
    obs /= total_c
    ge = 0
    for _ in range(n_perm):
        stat = 0.0
        for s, i in keep.items():
            v = values[i]
            perm = rng.permutation(len(v))
            sel = perm[: n_c[s]]
            rest = perm[n_c[s]:]
            stat += v[sel].sum() - n_c[s] * v[rest].mean()
        if abs(stat / total_c) >= abs(obs) - 1e-12:
            ge += 1
    return obs, (ge + 1) / (n_perm + 1), len(keep)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xnp", default=None)
    ap.add_argument("--master", default=None)
    ap.add_argument("--subspecies", default=None)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--out", default=str(REPO / "results" / "fig1" / "family_distribution.tsv"))
    ap.add_argument("--perms", type=int, default=10000)
    a = ap.parse_args()

    xnp = find(a.xnp, ROOT / "effector_candidates_main_tables" / "XNP_pipeline.xlsx", REPO / "data" / "XNP_pipeline.xlsx")
    master = find(a.master, ROOT / "effector_candidates_main_tables" / "pangenome_reference_gene_with_PD_curated.xlsx")
    sub_tsv = find(a.subspecies, REPO / "data" / "strain_subspecies.tsv")

    # ---- families -----------------------------------------------------------------------------
    allf = pd.read_excel(xnp, "all").dropna(subset=["pangenome_group_gene"])
    allf = allf.drop_duplicates("pangenome_group_gene").set_index(allf.drop_duplicates("pangenome_group_gene")["pangenome_group_gene"].astype(str))
    cand = pd.read_excel(xnp, "SB_hypothetical").dropna(subset=["pangenome_group_gene"])
    cand_groups = set(cand["pangenome_group_gene"].astype(str))
    allf["is_candidate"] = allf.index.isin(cand_groups)
    allf["hyp"] = allf["annotation"].astype(str).str.strip().str.lower().eq("hypothetical protein")
    allf["len"] = pd.to_numeric(allf["aa_lenght"], errors="coerce")
    print(f"Families: {len(allf)} | candidates found: {int(allf.is_candidate.sum())} of {len(cand_groups)} "
          f"| hypothetical: {int(allf.hyp.sum())}")

    bg_hyp = allf[(~allf["is_candidate"]) & allf["hyp"] & allf["len"].notna()]
    cd = allf[allf["is_candidate"] & allf["len"].notna()]

    # ---- A. category --------------------------------------------------------------------------
    print("\n=== A. Pangenome category")
    sets = {"candidates": cd, "other hypothetical": bg_hyp, "all other families": allf[~allf.is_candidate]}
    for name, d in sets.items():
        c = Counter(d["pangenome_category"].dropna())
        n = sum(c[k] for k in CATS)
        print(f"  {name:20s} n={n:5d}  " + "  ".join(f"{k.split()[0]} {100 * c[k] / n:4.1f}%" for k in CATS))
    # length bins from the pooled candidate + hypothetical background
    pooled = pd.concat([cd.assign(g=1), bg_hyp.assign(g=0)])
    cuts = np.quantile(pooled["len"], [.2, .4, .6, .8])
    pooled["bin"] = np.searchsorted(cuts, pooled["len"].values, side="right")
    rows_a, ps = [], []
    for cat in CATS:
        a_ = int((pooled.g.eq(1) & pooled.pangenome_category.eq(cat)).sum())
        b_ = int((pooled.g.eq(1) & ~pooled.pangenome_category.eq(cat)).sum())
        c_ = int((pooled.g.eq(0) & pooled.pangenome_category.eq(cat)).sum())
        d_ = int((pooled.g.eq(0) & ~pooled.pangenome_category.eq(cat)).sum())
        orr, lo, hi = odds_ratio(a_, b_, c_, d_)
        p = fisher_two_sided(a_, b_, c_, d_)
        tabs = []
        for k in range(5):
            s = pooled[pooled.bin == k]
            tabs.append((int((s.g.eq(1) & s.pangenome_category.eq(cat)).sum()), int((s.g.eq(1) & ~s.pangenome_category.eq(cat)).sum()),
                         int((s.g.eq(0) & s.pangenome_category.eq(cat)).sum()), int((s.g.eq(0) & ~s.pangenome_category.eq(cat)).sum())))
        mh, chi2, pm, used = cmh_tables(tabs)
        rows_a.append((cat, orr, lo, hi, p, mh, pm))
        ps.append(p)
    q = bh(ps)
    print("  vs other hypothetical families (Fisher exact | length-stratified Mantel-Haenszel):")
    for (cat, orr, lo, hi, p, mh, pm), qq in zip(rows_a, q):
        print(f"    {cat:17s} OR {orr:5.2f} [{lo:.2f}-{hi:.2f}]  p = {p:.2g} (BH q = {qq:.2g}) | MH OR {mh:.2f}, p = {pm:.2g}")

    # ---- presence matrix ---------------------------------------------------------------------
    ap_df = pd.read_excel(master, "absence_presence_ROARY")
    strain_cols = list(ap_df.columns)[ROARY_META_COLS:]
    mapping = {}
    for s in strain_cols:
        pref = Counter()
        for v in ap_df[s].dropna().astype(str).head(300):
            m = re.match(r"^(.*)_\d+$", v.strip().split()[0])
            if m:
                pref[m.group(1)] += 1
        if pref:
            mapping[s] = pref.most_common(1)[0][0]
    pres_df = ap_df.set_index(ap_df["Gene"].astype(str))[list(mapping)].notna()
    pres_df.columns = [mapping[c] for c in pres_df.columns]
    pres_df = pres_df[~pres_df.index.duplicated()]
    print(f"\nPresence matrix: {pres_df.shape[0]} families x {pres_df.shape[1]} strains")

    # ---- B. subspecies / host ------------------------------------------------------------------
    out_tab = pd.DataFrame(index=pres_df.index)
    out_tab["is_candidate"] = pres_df.index.isin(cand_groups)
    out_tab["hypothetical"] = allf["hyp"].reindex(pres_df.index)
    out_tab["category"] = allf["pangenome_category"].reindex(pres_df.index)

    def analyse(name, label_by_acc, min_group=1):
        accs = [x for x in pres_df.columns if x in label_by_acc]
        labels = [label_by_acc[x] for x in accs]
        keep_lab = {l for l, c in Counter(labels).items() if c >= min_group}
        accs = [x for x in accs if label_by_acc[x] in keep_lab]
        labels = [label_by_acc[x] for x in accs]
        print(f"\n=== B. {name}: {len(accs)} strains labelled, groups = {dict(Counter(labels))}")
        if len(set(labels)) < 2:
            print("  fewer than two groups; skipped")
            return
        X = pres_df[accs].values.astype(int)
        prev = X.sum(axis=1)
        informative = (prev > 0) & (prev < len(accs))
        nmi = np.full(len(prev), np.nan)
        nmi[informative] = nmi_matrix(X[informative], labels)
        out_tab[f"prev_{name}"] = prev
        out_tab[f"nmi_{name}"] = nmi
        is_c = out_tab["is_candidate"].values
        is_bg = (~is_c) & out_tab["hypothetical"].fillna(False).values.astype(bool)
        use = informative & (is_c | is_bg)
        edges = [0, 3, 10, 25, 45, len(accs) - 1]
        strata = np.searchsorted(edges, prev, side="left")
        v, c, s = nmi[use], is_c[use], strata[use]
        print(f"  mean NMI candidates {v[c].mean():.3f} | matched-pool hypothetical background {v[~c].mean():.3f} "
              f"(n = {int(c.sum())} vs {int((~c).sum())})")
        obs, p, used = strata_permutation(v, c, s, n_perm=a.perms)
        print(f"  prevalence-matched excess (candidates - background) = {obs:+.4f}; stratified permutation "
              f"p = {p:.3g} over {used} prevalence strata")
        # restricted families: >=80 % of one group, <=20 % in every other
        labs = sorted(set(labels))
        y = np.array(labels)
        frac = np.stack([X[:, y == g].mean(axis=1) for g in labs], axis=1)
        restricted = (frac.max(axis=1) >= .8) & ((frac.sum(axis=1) - frac.max(axis=1)) / (len(labs) - 1) <= .2)
        r_c = restricted[use & is_c].sum(), int((use & is_c).sum())
        r_b = restricted[use & is_bg].sum(), int((use & is_bg).sum())
        print(f"  group-restricted families (>=80 % in one, <=20 % in the others): candidates {r_c[0]}/{r_c[1]} "
              f"({100 * r_c[0] / r_c[1]:.1f}%) vs background {r_b[0]}/{r_b[1]} ({100 * r_b[0] / r_b[1]:.1f}%)")
        tabs = []
        for sid in np.unique(strata[use]):
            m = use & (strata == sid)
            tabs.append((int(restricted[m & is_c].sum()), int((m & is_c).sum() - restricted[m & is_c].sum()),
                         int(restricted[m & is_bg].sum()), int((m & is_bg).sum() - restricted[m & is_bg].sum())))
        mh, chi2, pm, used = cmh_tables(tabs)
        print(f"  prevalence-stratified Mantel-Haenszel: OR = {mh:.2f}, p = {pm:.3g}")

    sub = pd.read_csv(sub_tsv, sep="\t")
    sub = sub[sub["subspecies"].isin(SUBSP_KEEP)]
    analyse("subspecies", dict(zip(sub["accession"], sub["subspecies"])))

    # ---- host and country --------------------------------------------------------------------
    # Curated source first: Table S1 of Uceda-Campos et al. 2022 (host and country of isolation, with
    # the five non-accession strains listed by name). BioSample free text only fills the genomes S1 does
    # not cover (assemblies newer than 2021-07). Host is reduced to GENUS; free-text synonyms are folded.
    HOST_FIX = {"grape": "Vitis", "grapevine": "Vitis", "coffee": "Coffea", "citrus": "Citrus", "plum": "Prunus"}
    MISSING = {"", "na", "nan", "none", "missing", "not applicable", "not available", "not collected"}

    def host_genus(text):
        words = str(text).replace("(", " ").replace(")", " ").split()
        if not words or words[0].lower() in MISSING:
            return None
        first = words[0].strip(".,").lower()
        return HOST_FIX.get(first, first.title())

    prim = [ln.strip() for ln in open(REPO / "data" / "primary_genome_accessions.txt") if ln.strip()]
    host_raw, country, source = {}, {}, {}
    s1_path = REPO / "data" / "strain_metadata_uceda2022_S1.tsv"
    if s1_path.exists():
        s1 = pd.read_csv(s1_path, sep="\t", dtype=str)
        by_digits, by_name = {}, {}
        for _, r in s1.iterrows():
            m = re.search(r"(\d{9})", str(r["accession"]))
            if m:
                by_digits[m.group(1)] = r
            by_name[str(r["strain"]).strip().lower()] = r
        for p in prim:
            m = re.search(r"(\d{9})", p)
            r = by_digits.get(m.group(1)) if m else by_name.get(p.lower())
            if r is not None and host_genus(r["host"]):
                host_raw[p], source[p] = r["host"], "S1 (curated)"
                if str(r["country"]).lower() not in MISSING:
                    country[p] = str(r["country"]).strip()
    meta_path = Path(a.metadata) if a.metadata else REPO / "data" / "strain_metadata.tsv"
    if meta_path.exists():
        md = pd.read_csv(meta_path, sep="\t", dtype=str)
        for _, r in md.iterrows():
            if r["accession"] not in host_raw and host_genus(r["host"]):
                host_raw[r["accession"]], source[r["accession"]] = r["host"], "BioSample (free text)"
    print(f"\nHost known for {len(host_raw)} of {len(prim)} strains: " + str(dict(Counter(source.values()))))
    if host_raw:
        analyse("host", {k: host_genus(v) for k, v in host_raw.items()}, min_group=5)
    analyse("country", country, min_group=5)

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out_tab.to_csv(a.out, sep="\t")
    print(f"\nPer-family table -> {a.out}")
    print("Reminder: strains are clonal and unevenly sampled; p-values here rank evidence, they are not exact.")


if __name__ == "__main__":
    main()
