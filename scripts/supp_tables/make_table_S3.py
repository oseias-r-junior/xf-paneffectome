#!/usr/bin/env python3
"""Supplementary Table S3 - pan-genome mining of the Xyp candidates (Fig. 1).

S3 replaces the planned Roary-anchoring table. It has three parts, each written as
its own TSV in supplementary_tables/:

  TableS3a_filtering_funnel.tsv     per-stage counts of the Fig. 1A funnel
  TableS3b_per_genome_density.tsv   per-genome candidate counts and densities (Fig. 1B rings)
  TableS3c_enrichment_tests.tsv     every null/enrichment test quoted in the Results

Parts a and b are recomputed from source here. Part c is a transcription of the two
analysis scripts that own those tests; both were re-run on 2026-11-10 and their console
output is archived next to the tables as `enrichment_tests_log_2026-11-10.txt`, so each
row can be checked against the run that produced it:

  scripts/fig1_pangenome/12_localization_null_control.py  (localisation, motif evidence)
  scripts/fig1_pangenome/13_candidate_distribution.py     (pan-genome category, NMI)

Run from the project root (paper_pan_effectome):
    python xf-effectome-pangenome/scripts/supp_tables/make_table_S3.py
"""
import csv
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[3]
REPO = ROOT / "xf-effectome-pangenome"
OUT = REPO / "supplementary_tables"
XNP = ROOT / "effector_candidates_main_tables" / "XNP_pipeline.xlsx"
PANELB = ROOT / "figures" / "fig1_panelB_counts.tsv"
SUBSP = REPO / "data" / "strain_subspecies_final.tsv"

ID_COL = "gene_name"

# Fig. 1A: the funnel is a chain that BRANCHES at the end. NLS and mTP/cTP are sibling
# subsets of the candidate pool, not two further filtering steps.
CHAIN = [
    ("all", "All pan-genome proteins (original Prokka annotation)", "-"),
    ("secreted_proteins", "Predicted secreted", "SignalP 6.0 or SecretomeP 2.0"),
    ("no_TMD", "No transmembrane domain", "DeepTMHMM"),
    ("Subcellular_Localization", "Predicted plant-organelle localisation", "WoLF PSORT (plant model)"),
    ("SB_size_exclusion", "Below the size limit", "size exclusion"),
    ("SB_hypothetical", "Annotated only as hypothetical (Xyps)", "annotation filter"),
]
BRANCHES = [
    ("NLS", "Nuclear localisation signal", "NLStradamus / NucPred"),
    ("mTP_cTP", "Organelle transit peptide (mTP or cTP)", "TargetP 2.0"),
]
LEGACY = {"size_exclusion", "hypothetical"}
EXPECTED = {"all": 4288, "secreted_proteins": 1034, "no_TMD": 912,
            "Subcellular_Localization": 539, "SB_size_exclusion": 474,
            "SB_hypothetical": 421, "NLS": 27, "mTP_cTP": 23}

# Part c. Transcribed from the two re-runs archived in the log file; `source` names the script.
TESTS = [
    # test_group, comparison, class, candidate_value, background_value, statistic, OR, CI, p, q, source
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "core genome",
     "11.6%", "16.1%", "Fisher exact (two-sided)", "0.69", "0.50-0.94", "0.02", "0.03", "13"),
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "core genome",
     "11.6%", "16.1%", "Mantel-Haenszel, 5 length bins", "0.57", "-", "0.0012", "-", "13"),
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "accessory genome",
     "70.5%", "64.6%", "Fisher exact (two-sided)", "1.31", "1.05-1.64", "0.02", "0.03", "13"),
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "accessory genome",
     "70.5%", "64.6%", "Mantel-Haenszel, 5 length bins", "1.37", "-", "0.0076", "-", "13"),
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "singleton",
     "17.8%", "19.3%", "Fisher exact (two-sided)", "0.91", "0.69-1.19", "0.5", "0.5", "13"),
    ("Pan-genome category", "421 candidates vs 2,531 other hypothetical families", "singleton",
     "17.8%", "19.3%", "Mantel-Haenszel, 5 length bins", "0.95", "-", "0.79", "-", "13"),

    ("Organelle composition", "421 candidates vs 1,440 organelle-called non-candidates", "all three classes",
     "-", "-", "chi-square, 2 df = 21.11", "-", "-", "2.6e-05", "-", "12"),
    ("Organelle composition", "421 candidates vs 1,440 organelle-called non-candidates", "Chloroplast",
     "60.1%", "64.2%", "Fisher exact (two-sided)", "0.84", "0.67-1.05", "0.14", "0.14", "12"),
    ("Organelle composition", "421 candidates vs 1,440 organelle-called non-candidates", "Nucleus",
     "24.9%", "15.7%", "Fisher exact (two-sided)", "1.78", "1.37-2.32", "2.4e-05", "7.3e-05", "12"),
    ("Organelle composition", "421 candidates vs 1,440 organelle-called non-candidates", "Mitochondria",
     "15.0%", "20.1%", "Fisher exact (two-sided)", "0.70", "0.52-0.94", "0.016", "0.025", "12"),

    ("Organelle composition at the secretion filter", "600 secreted vs 1,261 not secreted", "all three classes",
     "-", "-", "chi-square, 2 df = 20.44", "-", "-", "3.6e-05", "-", "12"),
    ("Organelle composition at the secretion filter", "600 secreted vs 1,261 not secreted", "Chloroplast",
     "64.0%", "62.9%", "Fisher exact (two-sided)", "1.05", "0.86-1.28", "0.68", "0.68", "12"),
    ("Organelle composition at the secretion filter", "600 secreted vs 1,261 not secreted", "Nucleus",
     "22.0%", "15.8%", "Fisher exact (two-sided)", "1.51", "1.18-1.92", "0.0015", "0.0022", "12"),
    ("Organelle composition at the secretion filter", "600 secreted vs 1,261 not secreted", "Mitochondria",
     "14.0%", "21.3%", "Fisher exact (two-sided)", "0.60", "0.46-0.78", "0.00014", "0.00043", "12"),

    ("Host-targeting motif evidence", "candidates vs pan-genome minus candidates (organelle-called)", "any NLS or mTP/cTP",
     "11.6%", "11.2%", "Mantel-Haenszel, 5 length bins (chi2 = 0.61)", "1.17", "-", "0.44", "-", "12"),
    ("Host-targeting motif evidence", "candidates vs pan-genome minus candidates (organelle-called)",
     "motif concordant with the predicted organelle",
     "7.4%", "4.8%", "Mantel-Haenszel, 5 length bins (chi2 = 4.44)", "1.68", "-", "0.035", "-", "12"),

    ("Association with strain groups (NMI)", "308 candidates vs 1,792 prevalence-matched hypothetical families",
     "subspecies (71 strains: 29 multiplex, 23 pauca, 19 fastidiosa)",
     "mean NMI 0.182", "mean NMI 0.187", "stratified permutation, 10,000 perms, 5 strata; excess -0.0068",
     "-", "-", "0.405", "-", "13"),
    ("Association with strain groups (NMI)", "349 candidates vs 1,940 prevalence-matched hypothetical families",
     "host genus (78 strains, 6 genera with n >= 5)",
     "mean NMI 0.094", "mean NMI 0.099", "stratified permutation, 10,000 perms, 5 strata; excess +0.0010",
     "-", "-", "0.733", "-", "13"),
    ("Association with strain groups (NMI)", "340 candidates vs 1,920 prevalence-matched hypothetical families",
     "country of isolation (83 strains, 5 countries with n >= 5)",
     "mean NMI 0.090", "mean NMI 0.087", "stratified permutation, 10,000 perms, 5 strata; excess +0.0017",
     "-", "-", "0.648", "-", "13"),

    ("Group-restricted families", "candidates vs prevalence-matched hypothetical background",
     "subspecies-restricted (>=80% in one group, <=20% in the others)",
     "43/308 (14.0%)", "280/1,792 (15.6%)", "prevalence-stratified Mantel-Haenszel", "0.83", "-", "0.418", "-", "13"),
    ("Group-restricted families", "candidates vs prevalence-matched hypothetical background", "host-restricted",
     "36/349 (10.3%)", "203/1,940 (10.5%)", "prevalence-stratified Mantel-Haenszel", "0.98", "-", "0.995", "-", "13"),
    ("Group-restricted families", "candidates vs prevalence-matched hypothetical background", "country-restricted",
     "20/340 (5.9%)", "85/1,920 (4.4%)", "prevalence-stratified Mantel-Haenszel", "1.26", "-", "0.512", "-", "13"),
]
SRC = {
    "12": "scripts/fig1_pangenome/12_localization_null_control.py",
    "13": "scripts/fig1_pangenome/13_candidate_distribution.py",
}


def write_tsv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print(f"  {path.name}: {len(rows)} rows")


def part_a():
    wb = openpyxl.load_workbook(XNP, read_only=True, data_only=True)
    sets, nrows = {}, {}
    for ws in wb.worksheets:
        it = ws.iter_rows(values_only=True)
        head = next(it)
        try:
            k = list(head).index(ID_COL)
        except ValueError:
            continue
        vals = [r[k] for r in it if r[k] not in (None, "")]
        sets[ws.title] = set(str(v) for v in vals)
        nrows[ws.title] = len(vals)
    wb.close()

    problems = [f"{s}: expected {n}, got {len(sets.get(s, ()))}"
                for s, n in EXPECTED.items() if len(sets.get(s, ())) != n]
    nls, tp = sets["NLS"], sets["mTP_cTP"]
    if len(nls | tp) != 49 or len(nls & tp) != 1:
        problems.append(f"union/overlap: expected 49/1, got {len(nls | tp)}/{len(nls & tp)}")

    rows = []
    for i, (sheet, label, method) in enumerate(CHAIN):
        n = len(sets[sheet])
        prev = len(sets[CHAIN[i - 1][0]]) if i else ""
        removed = prev - n if i else ""
        rows.append([i + 1, "sequential filter", label, method, n, nrows[sheet],
                     nrows[sheet] - n, removed,
                     f"{100 * n / len(sets['all']):.1f}", ""])
    for sheet, label, method in BRANCHES:
        n = len(sets[sheet])
        rows.append(["6a" if sheet == "NLS" else "6b", "subset of the candidate pool",
                     label, method, n, nrows[sheet], nrows[sheet] - n, "",
                     f"{100 * n / len(sets['SB_hypothetical']):.1f}",
                     "sibling subset of step 6, not a further filter"])
    rows.append(["6a+6b", "union of the two subsets",
                 "Candidates with any predicted host-targeting signal", "-",
                 len(nls | tp), "", "", "", f"{100 * len(nls | tp) / len(sets['SB_hypothetical']):.1f}",
                 f"{len(nls & tp)} candidate carries both"])
    for sheet in sorted(LEGACY):
        if sheet in sets:
            rows.append(["-", "legacy sheet, not used in Fig. 1A", sheet, "-",
                         len(sets[sheet]), nrows[sheet], nrows[sheet] - len(sets[sheet]), "", "",
                         "older parallel path; the `hypothetical` sheet is identical to `NLS`"
                         if sets[sheet] == nls else "older parallel path"])

    write_tsv(OUT / "TableS3a_filtering_funnel.tsv",
              ["step", "step_type", "stage", "method", "n_unique_genes", "n_spreadsheet_rows",
               "n_duplicate_rows", "n_removed_at_this_step", "percent_of_pangenome", "note"], rows)
    return problems


def part_b():
    subsp = {}
    if SUBSP.exists():
        with open(SUBSP, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = r.get("accession") or r.get("strain")
                subsp[str(key)] = r.get("subspecies", "")
    with open(PANELB, encoding="utf-8") as fh:
        src = list(csv.DictReader(fh, delimiter="\t"))

    rows = []
    for r in src:
        acc = r["accession"]
        rows.append([acc, r["strain"], subsp.get(acc, "unassigned"), r["genes_total"], r["total"],
                     r["Chloroplast"], r["Nucleus"], r["Mitochondria"],
                     r["core genome"], r["accessory genome"], r["singleton"],
                     r["Chloroplast_per1k"], r["Nucleus_per1k"], r["Mitochondria_per1k"],
                     r["total_per1k"]])
    rows.sort(key=lambda x: (x[2], x[1]))
    write_tsv(OUT / "TableS3b_per_genome_density.tsv",
              ["accession", "strain", "subspecies", "genes_in_genome", "candidates_present",
               "candidates_Chloroplast", "candidates_Nucleus", "candidates_Mitochondria",
               "candidates_core", "candidates_accessory", "candidates_singleton",
               "Chloroplast_per_1000_genes", "Nucleus_per_1000_genes",
               "Mitochondria_per_1000_genes", "all_candidates_per_1000_genes"], rows)

    def rng(col):
        v = [float(r[col]) for r in src]
        return min(v), max(v)
    print("     ranges per 1,000 genes: "
          + "; ".join(f"{c.split('_')[0]} {rng(c)[0]:.1f}-{rng(c)[1]:.1f}"
                      for c in ("Chloroplast_per1k", "Nucleus_per1k", "Mitochondria_per1k")))
    print(f"     genomes: {len(src)}; every genome carries >= 1 candidate: "
          f"{all(int(r['total']) > 0 for r in src)}")


def part_c():
    rows = [list(t[:-1]) + [SRC[t[-1]]] for t in TESTS]
    write_tsv(OUT / "TableS3c_enrichment_tests.tsv",
              ["test_group", "comparison", "class_or_label", "candidates", "background",
               "statistic", "odds_ratio", "OR_95CI", "p_value", "BH_q", "source_script"], rows)


def main():
    if not XNP.exists():
        sys.exit(f"not found: {XNP}")
    OUT.mkdir(parents=True, exist_ok=True)
    print("Table S3a - filtering funnel")
    problems = part_a()
    print("Table S3b - per-genome density")
    part_b()
    print("Table S3c - enrichment tests")
    part_c()
    if problems:
        print("\nWARNING - the workbook no longer matches the manuscript's reported counts:")
        for p in problems:
            print("   ", p)
    else:
        print("\nAll funnel counts match the manuscript (4,288 -> 1,034 -> 912 -> 539 -> 474 -> 421; "
              "49 targeted = 27 NLS + 23 TP - 1 both).")


if __name__ == "__main__":
    main()
