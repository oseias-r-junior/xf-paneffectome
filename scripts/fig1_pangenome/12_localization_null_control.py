#!/usr/bin/env python3
"""Null control for the organelle-localisation rings of Figure 1B.

QUESTION. The 421 candidates are 60 % "Chloroplast", 25 % "Nucleus", 15 % "Mitochondria" (WoLF PSORT
plant model, column PsortP). Organelles descend from bacteria, so plant-trained predictors call many
BACTERIAL proteins organellar whatever they do. Without a null, that composition cannot be read as
biology. This script asks: does the candidate set differ in its organelle composition from the
proteins it was drawn from?

NULL (taken from the same workbook, so nothing new is run):
  FORMAL TEST   every protein family in the pangenome (sheet `all`), minus the candidates. This is the
                predictor's baseline behaviour on bacterial proteins.
  DESCRIPTIVE   composition at each funnel stage (all -> secreted -> no_TMD -> Subcellular_Localization
                -> candidates), shown in the figure with Wilson CIs. It is NOT tested against "secreted
                minus candidates": what is left there was removed by the later size/annotation
                filters, so it differs from the candidates for reasons unrelated to localisation.
Only proteins with an organelle call (Chloroplast / Nucleus / Mitochondria) enter the composition
test, so the comparison is "given an organelle call, which one" and is not circular with the funnel
step that required a call. CAVEAT to state in the text: the candidates are also small and secreted,
which the `all` null is not; a difference in composition therefore cannot be attributed to
localisation biology alone.

TESTS. Chi-square (2 df) on the 2 x 3 table; per class Fisher exact (two-sided), odds ratio with a
Woolf 95 % CI, Benjamini-Hochberg across the three classes. Standard library + openpyxl (+ matplotlib
for the figure; skipped if missing).

Run (laptop/WSL, or CCAST with the workbook copied to data/):
    python xf-effectome-pangenome/scripts/fig1_pangenome/12_localization_null_control.py
Outputs: results/fig1/localization_null_control.tsv and .png (inside the repo).
"""
import argparse
import math
import os
import sys

import openpyxl

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CLASSES = ["Chloroplast", "Nucleus", "Mitochondria"]
CANDIDATE_SHEET = "SB_hypothetical"
NULL_SHEETS = ["all"]                                    # formal test
STAGES = ["all", "secreted_proteins", "no_TMD", "Subcellular_Localization"]   # descriptive, then candidates


def find_xlsx(given):
    for c in ([given] if given else []) + [
        os.path.join(REPO, "..", "effector_candidates_main_tables", "XNP_pipeline.xlsx"),
        os.path.join(REPO, "data", "XNP_pipeline.xlsx"),
    ]:
        if c and os.path.exists(c):
            return c
    sys.exit("XNP_pipeline.xlsx not found; pass --xlsx")


def read_sheet(wb, name):
    """{gene_name: PsortP} for one sheet."""
    ws = wb[name]
    rows = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(rows)]
    ig, ip = header.index("gene_name"), header.index("PsortP")
    out = {}
    for r in rows:
        if r[ig]:
            out[str(r[ig]).strip()] = (str(r[ip]).strip() if r[ip] else "")
    return out


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher p for [[a, b], [c, d]] from the hypergeometric distribution."""
    n1, n2, k = a + b, c + d, a + c
    n = n1 + n2

    def pmf(x):
        return math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n, k)

    lo, hi = max(0, k - n2), min(k, n1)
    p_obs = pmf(a)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p_obs * (1 + 1e-9)))


def odds_ratio(a, b, c, d):
    if min(a, b, c, d) == 0:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    orr = (a / b) / (c / d)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return orr, math.exp(math.log(orr) - 1.96 * se), math.exp(math.log(orr) + 1.96 * se)


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj, prev = [0.0] * m, 1.0
    for rank, i in reversed(list(enumerate(order, start=1))):
        prev = min(prev, pvals[i] * m / rank)
        adj[i] = prev
    return adj


def read_evidence(wb, name):
    """{gene_name: (PsortP, has_NLS, TargetP-like compartment, aa length)} for one sheet."""
    ws = wb[name]
    rows = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(rows)]
    ix = {h: i for i, h in enumerate(header)}
    len_col = "aa_lenght" if "aa_lenght" in ix else "aa_length"
    out = {}
    for r in rows:
        if not r[ix["gene_name"]]:
            continue
        try:
            length = float(r[ix[len_col]])
        except (TypeError, ValueError):
            continue
        out[str(r[ix["gene_name"]]).strip()] = (
            str(r[ix["PsortP"]] or "").strip(), str(r[ix["NLS"]] or "").strip() == "1",
            str(r[ix["compartment"]] or "").strip(), length)
    return out


def has_evidence(e, concordant):
    psort, nls, comp, _ = e
    if concordant:
        return ((nls and psort == "Nucleus") or (comp in ("cTP", "lTP") and psort == "Chloroplast")
                or (comp == "mTP" and psort == "Mitochondria"))
    return nls or comp in ("mTP", "cTP", "lTP")


def cmh_by_length(cand, bg, concordant, n_bins=5):
    """Cochran-Mantel-Haenszel test of 'motif evidence' candidates vs background, stratified by
    protein-length quantile (pooled). Returns (MH odds ratio, chi-square, p, strata used)."""
    org = [e for e in list(cand.values()) + list(bg.values()) if e[0] in CLASSES]
    lens = sorted(e[3] for e in org)
    cuts = [lens[int(len(lens) * k / n_bins)] for k in range(1, n_bins)]

    def stratum(length):
        return sum(length > c for c in cuts)

    tabs = [[0, 0, 0, 0] for _ in range(n_bins)]   # a=cand+, b=cand-, c=bg+, d=bg-
    for group, is_c in ((cand, True), (bg, False)):
        for e in group.values():
            if e[0] not in CLASSES:
                continue
            pos = has_evidence(e, concordant)
            idx = (0 if pos else 1) if is_c else (2 if pos else 3)
            tabs[stratum(e[3])][idx] += 1
    num = den = d_obs = d_exp = var = 0.0
    used = 0
    for a_, b_, c_, d_ in tabs:
        n = a_ + b_ + c_ + d_
        if n < 2 or (a_ + b_) == 0 or (c_ + d_) == 0:
            continue
        used += 1
        num += a_ * d_ / n
        den += b_ * c_ / n
        d_obs += a_
        d_exp += (a_ + b_) * (a_ + c_) / n
        var += (a_ + b_) * (c_ + d_) * (a_ + c_) * (b_ + d_) / (n * n * (n - 1))
    if var == 0:
        return float("nan"), float("nan"), float("nan"), used
    chi2 = (abs(d_obs - d_exp) - 0.5) ** 2 / var
    return (num / den if den else float("inf")), chi2, math.erfc(math.sqrt(chi2 / 2)), used


def test_block(label, name_a, ca, name_b, cb):
    """Composition test between two DISJOINT groups of organelle-called proteins; returns TSV rows."""
    na, nb = sum(ca), sum(cb)
    tot = [ca[i] + cb[i] for i in range(3)]
    chi2 = sum((obs - tot[i] * n / (na + nb)) ** 2 / (tot[i] * n / (na + nb))
               for i in range(3) for obs, n in ((ca[i], na), (cb[i], nb)) if tot[i])
    p_chi = math.exp(-chi2 / 2)
    ps, ors = [], []
    for i in range(3):
        a_, b_, c_, d_ = ca[i], na - ca[i], cb[i], nb - cb[i]
        ps.append(fisher_two_sided(a_, b_, c_, d_))
        ors.append(odds_ratio(a_, b_, c_, d_))
    padj = bh(ps)
    print(f"\n--- {label}: {name_a} (n={na}) vs {name_b} (n={nb}); chi-square = {chi2:.2f}, p = {p_chi:.2g}")
    rows = []
    for i, cl in enumerate(CLASSES):
        pa, pb = 100 * ca[i] / na, 100 * cb[i] / nb
        print(f"    {cl:13s} {name_a} {pa:5.1f} %  vs  {name_b} {pb:5.1f} %   "
              f"OR {ors[i][0]:.2f} [{ors[i][1]:.2f}-{ors[i][2]:.2f}]  Fisher p = {ps[i]:.2g}  BH q = {padj[i]:.2g}")
        rows.append([label, cl, ca[i], na, cb[i], nb, f"{pa:.1f}", f"{pb:.1f}", f"{ors[i][0]:.3f}",
                     f"{ors[i][1]:.3f}", f"{ors[i][2]:.3f}", f"{ps[i]:.3g}", f"{padj[i]:.3g}",
                     f"{chi2:.2f}", f"{p_chi:.3g}"])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", default=None)
    ap.add_argument("--outdir", default=os.path.join(REPO, "results", "fig1"))
    a = ap.parse_args()

    wb = openpyxl.load_workbook(find_xlsx(a.xlsx), read_only=True, data_only=True)
    cand = read_sheet(wb, CANDIDATE_SHEET)
    cand_counts = [sum(1 for v in cand.values() if v == c) for c in CLASSES]
    print(f"Candidates ({CANDIDATE_SHEET}): {len(cand)} | organelle-called: {sum(cand_counts)} "
          f"| {dict(zip(CLASSES, cand_counts))}")

    rows, plot_groups = [], []
    for sheet in NULL_SHEETS:
        full = read_sheet(wb, sheet)
        bg = {k: v for k, v in full.items() if k not in cand}
        bg_counts = [sum(1 for v in bg.values() if v == c) for c in CLASSES]
        called = sum(bg_counts)
        print(f"\n--- null: {sheet}  ({len(full)} proteins, {len(bg)} after removing candidates)")
        print(f"    proteins with ANY organelle call: {called} ({100 * called / max(len(bg), 1):.0f} %) "
              f"-> the predictor calls this fraction of non-candidates organellar")
        n_c, n_b = sum(cand_counts), called
        tot = [cand_counts[i] + bg_counts[i] for i in range(3)]
        chi2 = 0.0
        for i in range(3):
            for obs, n in ((cand_counts[i], n_c), (bg_counts[i], n_b)):
                exp = tot[i] * n / (n_c + n_b)
                chi2 += (obs - exp) ** 2 / exp if exp else 0.0
        p_chi = math.exp(-chi2 / 2)   # exact survival function for 2 degrees of freedom
        ps, ors = [], []
        for i in range(3):
            a_, b_, c_, d_ = cand_counts[i], n_c - cand_counts[i], bg_counts[i], n_b - bg_counts[i]
            ps.append(fisher_two_sided(a_, b_, c_, d_))
            ors.append(odds_ratio(a_, b_, c_, d_))
        padj = bh(ps)
        print(f"    composition chi-square (2 df) = {chi2:.2f}, p = {p_chi:.2g}")
        for i, cl in enumerate(CLASSES):
            pc, pb = 100 * cand_counts[i] / n_c, 100 * bg_counts[i] / n_b
            print(f"    {cl:13s} candidates {pc:5.1f} %  vs  null {pb:5.1f} %   "
                  f"OR {ors[i][0]:.2f} [{ors[i][1]:.2f}-{ors[i][2]:.2f}]  Fisher p = {ps[i]:.2g}  BH q = {padj[i]:.2g}")
            rows.append([sheet, cl, cand_counts[i], n_c, bg_counts[i], n_b, f"{pc:.1f}", f"{pb:.1f}",
                         f"{ors[i][0]:.3f}", f"{ors[i][1]:.3f}", f"{ors[i][2]:.3f}", f"{ps[i]:.3g}",
                         f"{padj[i]:.3g}", f"{chi2:.2f}", f"{p_chi:.3g}"])

    # Descriptive funnel: composition among organelle-called proteins at each stage (no test).
    print("\nComposition among organelle-called proteins at each funnel stage:")
    for sheet in STAGES:
        d = read_sheet(wb, sheet)
        cnt = [sum(1 for v in d.values() if v == c) for c in CLASSES]
        n = sum(cnt)
        label = sheet.replace("_", "\n", 1) if len(sheet) > 12 else sheet
        plot_groups.append((f"{label}\n(n={n})", cnt))
        print(f"  {sheet:26s} n={n:5d}  " + "  ".join(f"{c} {100 * x / n:4.1f}%" for c, x in zip(CLASSES, cnt)))
    plot_groups.append((f"candidates\n(n={sum(cand_counts)})", cand_counts))
    print(f"  {'candidates':26s} n={sum(cand_counts):5d}  "
          + "  ".join(f"{c} {100 * x / sum(cand_counts):4.1f}%" for c, x in zip(CLASSES, cand_counts)))

    # WHERE does the composition change? Two DISJOINT comparisons along the funnel, so the tests are valid:
    #   (1) not-secreted vs secreted   -> is the shift created by the secretion filter?
    #   (2) the later filters (size, 'hypothetical') are only comparable to the secreted set when they
    #       are not nested, so the candidates are described (above) but deliberately not re-tested here.
    all_d, sec_d = read_sheet(wb, "all"), read_sheet(wb, "secreted_proteins")
    nonsec = {k: v for k, v in all_d.items() if k not in sec_d}
    c_non = [sum(1 for v in nonsec.values() if v == c) for c in CLASSES]
    c_sec = [sum(1 for v in sec_d.values() if v == c) for c in CLASSES]
    rows += test_block("secretion_filter", "secreted", c_sec, "not_secreted", c_non)

    # Does adding sequence-motif evidence (NLS or TP) separate the candidates? Length matters: NLS
    # predictors find more motifs in longer proteins and the candidates are small (<40 kDa), so the
    # raw rate is compared AFTER stratifying by length.
    ev_cand, ev_all = read_evidence(wb, CANDIDATE_SHEET), read_evidence(wb, "all")
    ev_bg = {k: v for k, v in ev_all.items() if k not in ev_cand}
    print("\n--- motif evidence among organelle-called proteins: candidates vs pangenome minus candidates")
    for name, conc in (("any NLS/TP", False), ("concordant with predicted organelle", True)):
        for_c = [e for e in ev_cand.values() if e[0] in CLASSES]
        for_b = [e for e in ev_bg.values() if e[0] in CLASSES]
        pc = sum(has_evidence(e, conc) for e in for_c) / len(for_c)
        pb = sum(has_evidence(e, conc) for e in for_b) / len(for_b)
        orr, chi2, p, used = cmh_by_length(ev_cand, ev_bg, conc)
        mc = sorted(e[3] for e in for_c)[len(for_c) // 2]
        mb = sorted(e[3] for e in for_b)[len(for_b) // 2]
        print(f"    {name:38s} candidates {100 * pc:4.1f} %  vs  background {100 * pb:4.1f} %  "
              f"| length-stratified (5 bins, {used} used): MH OR = {orr:.2f}, chi2 = {chi2:.2f}, p = {p:.2g}")
    print(f"    median length (aa): candidates {mc:.0f} vs background {mb:.0f}")

    os.makedirs(a.outdir, exist_ok=True)
    out_tsv = os.path.join(a.outdir, "localization_null_control.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("null\tclass\tcand_n\tcand_total\tnull_n\tnull_total\tcand_pct\tnull_pct\tOR\tOR_lo\tOR_hi"
                 "\tfisher_p\tBH_q\tchi2\tchi2_p\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"\nTable -> {out_tsv}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        colors = {"Chloroplast": "#2a9d8f", "Nucleus": "#457b9d", "Mitochondria": "#e63946"}
        fig, ax = plt.subplots(figsize=(8.5, 4))
        width = 0.25
        for j, cl in enumerate(CLASSES):
            xs, ys, lo, hi = [], [], [], []
            for g, (label, counts) in enumerate(plot_groups):
                n = sum(counts)
                p = counts[j] / n
                l, h = wilson(counts[j], n)
                xs.append(g + (j - 1) * width); ys.append(100 * p); lo.append(100 * (p - l)); hi.append(100 * (h - p))
            ax.bar(xs, ys, width, yerr=[lo, hi], color=colors[cl], label=cl, capsize=2)
        ax.set_xticks(range(len(plot_groups)))
        ax.set_xticklabels([g[0] for g in plot_groups], fontsize=8)
        ax.set_ylabel("% of organelle-called proteins")
        ax.set_title("Predicted organelle composition along the filtering funnel (WoLF PSORT, plant)", fontsize=9)
        ax.set_ylim(0, 82)
        ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center")   # clear of the tallest error bars
        fig.tight_layout()
        out_png = os.path.join(a.outdir, "localization_null_control.png")
        fig.savefig(out_png, dpi=300)
        print(f"Figure -> {out_png}")
    except ImportError:
        print("(matplotlib not available: figure skipped)")


if __name__ == "__main__":
    main()
