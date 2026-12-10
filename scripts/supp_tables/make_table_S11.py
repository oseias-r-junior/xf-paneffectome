#!/usr/bin/env python3
"""Supplementary Table S11 - published-omics evidence matrix for the Xyps (Fig. 5).

Fig. 5B shows the 45 best-covered rows of this matrix as a heat map; the table gives the
full, machine-readable version for every candidate that can be cross-referenced at all,
plus the candidates that cannot.

  TableS11a_omics_evidence.tsv   one row per candidate with a Temecula1 (PD) or 9a5c (XF)
                                 counterpart: abundance, ratio, per-study detection, module
  TableS11b_coverage_summary.tsv the counts quoted in the Results

Sources (all under qc/fig2/, produced by scripts/fig2_secretome_transcriptome/):
  crossref_long.tsv             per-study, per-locus detection calls
  omv_abundance_wide.tsv        Feitosa-Junior et al. 2019, share of Scaffold Score per 10,000
  desouza2020_strain_ratio.tsv  de Souza et al. 2020, log2 Fb7/9a5c
  wgcna_modules.tsv             Pierry et al. 2026, WGCNA co-expression module

Candidate -> PD/XF identity is taken from the `unified_annotation` column of
XNP_pipeline.xlsx (sheet SB_hypothetical), the same rule the figure script uses; that
mapping itself came from reciprocal best-hit BLASTP plus a locus-tag dictionary
(scripts/fig2_secretome_transcriptome/03_map_candidates_to_references.py, run on CCAST).

Run from the project root (paper_pan_effectome):
    python xf-effectome-pangenome/scripts/supp_tables/make_table_S11.py
"""
import csv
import re
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[3]
REPO = ROOT / "xf-effectome-pangenome"
QC = REPO / "qc" / "fig2"
QC_ALT = ROOT / "qc" / "fig2"
OUT = REPO / "supplementary_tables"
XNP = ROOT / "effector_candidates_main_tables" / "XNP_pipeline.xlsx"

TAG = re.compile(r"\b(PD|XF)_?(\d{3,4})\b")
XYPS = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3", "PD1168": "Xyp4", "PD1055": "Xyp5"}
MODULE_NAME = {"dimgrey": "Module 1 (9a5c-associated)",
               "darkgrey": "Module 2 (Temecula1-associated)",
               "silver": "Module 3 (early exponential)"}
ABUND_STRAINS = ["Temecula1", "9a5c", "Fb7"]
# study label in crossref_long -> (column name, evidence family)
STUDIES = {
    "Mendes (2016)": ("Mendes2016_secretome_9a5c", "protein"),
    "Ruf (2025)": ("Ruf2025_vesicles_Temecula1", "protein"),
    "Feitosa-Junior (2019)": ("FeitosaJunior2019_OMV_detected", "protein"),
    "de Souza (2020)": ("deSouza2020_secretome_detected", "protein"),
    "Chen (2019)": ("Chen2019_differential_expression", "RNA"),
    "rpfF regulon": ("Wang2012_RpfF_regulon", "RNA"),
}


def pick(name):
    for base in (QC, QC_ALT):
        if (base / name).exists():
            return base / name
    sys.exit(f"not found in qc/fig2: {name}")


def norm(x):
    m = TAG.search(str(x))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_candidates():
    wb = openpyxl.load_workbook(XNP, read_only=True, data_only=True)

    def sheet(title):
        ws = wb[title]
        it = ws.iter_rows(values_only=True)
        head = [str(h) for h in next(it)]
        return head, [r for r in it if r[0] not in (None, "")]

    head, rows = sheet("SB_hypothetical")
    gi, ui, ai = head.index("gene_name"), head.index("unified_annotation"), head.index("annotation")
    ci = head.index("No. isolates")
    pci = head.index("pangenome_category")
    nls = {str(r[0]) for r in sheet("NLS")[1]}
    tp = {str(r[0]) for r in sheet("mTP_cTP")[1]}
    wb.close()

    seen, cands = set(), []
    for r in rows:
        g = str(r[gi])
        if g in seen:
            continue
        seen.add(g)
        targeting = ("NLS+TP" if g in nls and g in tp else
                     "NLS" if g in nls else "TP" if g in tp else "")
        cands.append({"gene_name": g, "PD": norm(r[ui]), "targeting": targeting,
                      "n_isolates": r[ci], "pangenome_category": r[pci]})
    return cands


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cands = load_candidates()
    mapped = [c for c in cands if c["PD"]]
    print(f"candidates: {len(cands)} | with a PD/XF counterpart: {len(mapped)}")

    xr = read_tsv(pick("crossref_long.tsv"))
    labels = set()
    hits = {}
    for r in xr:
        tag = norm(r.get("locus_tag_pd") or r.get("locus_tag"))
        if not tag:
            continue
        label = f"{r['study']} ({float(r['year']):.0f})" if r.get("year") else r["study"]
        labels.add(label)
        if r["detected"] == "1":
            hits.setdefault(tag, set()).add(label)

    unknown = labels - set(STUDIES)
    if unknown:
        print("NOTE study labels in crossref_long not mapped to a column:", sorted(unknown))

    abund = {r["locus_tag"]: r for r in read_tsv(pick("omv_abundance_wide.tsv"))}
    ratio = {r["PD"]: r["log2FC_Fb7_vs_9a5c"] for r in read_tsv(pick("desouza2020_strain_ratio.tsv"))}
    mods = {r["PD"]: r["module"] for r in read_tsv(pick("wgcna_modules.tsv"))}

    study_cols = [STUDIES[s][0] for s in STUDIES]
    rows_out = []
    n_any_study = n_any_evidence = 0
    for c in mapped:
        t = c["PD"]
        a = abund.get(t, {})
        a_vals = [a.get(s, "") for s in ABUND_STRAINS]
        det = {STUDIES[s][0]: ("1" if s in hits.get(t, ()) else "0") for s in STUDIES}
        module = MODULE_NAME.get(mods.get(t, ""), "")
        any_study = any(v == "1" for v in det.values())
        any_evidence = any_study or any(v not in ("", None) for v in a_vals) or t in ratio or bool(module)
        n_any_study += any_study
        n_any_evidence += any_evidence
        rows_out.append([c["gene_name"], XYPS.get(t, ""), t, c["targeting"],
                         c["pangenome_category"], c["n_isolates"]]
                        + a_vals + [ratio.get(t, "")]
                        + [det[k] for k in study_cols]
                        + [module, sum(v == "1" for v in det.values()),
                           "yes" if any_evidence else "no"])
    rows_out.sort(key=lambda r: (-int(r[-2]), r[2]))

    header = (["gene_name", "xyp_name", "reference_locus_tag", "host_targeting_signal",
               "pangenome_category", "n_isolates"]
              + [f"OMV_abundance_{s}" for s in ABUND_STRAINS]
              + ["deSouza2020_log2FC_Fb7_vs_9a5c"] + study_cols
              + ["Pierry2026_WGCNA_module", "n_studies_detected", "any_evidence"])
    with open(OUT / "TableS11a_omics_evidence.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows_out)

    targeted = [c for c in cands if c["targeting"]]
    targeted_mapped = [c for c in mapped if c["targeting"]]
    summary = [
        ["Candidates (Xyps) in total", len(cands), ""],
        ["With a Temecula1 (PD) or 9a5c (XF) counterpart", len(mapped),
         "only these can be cross-referenced against the published datasets"],
        ["Without a counterpart", len(cands) - len(mapped),
         "unmeasurable by those studies; not disproven by them"],
        ["Candidates with a predicted host-targeting signal", len(targeted), "27 NLS + 23 mTP/cTP - 1 both"],
        ["  of those, with a counterpart", len(targeted_mapped),
         "the targeting-signal criterion and external evidence overlap little"],
        ["Counterpart candidates detected in at least one dataset", n_any_study,
         "detection call in at least one of the six studies; this is the number quoted in the Results "
         "and the row set drawn in Fig. 5B"],
        ["Counterpart candidates with any evidence of any kind", n_any_evidence,
         "the row above, plus candidates that carry only a quantitative value: OMV abundance, "
         "Fb7/9a5c ratio, or a WGCNA module assignment"],
    ]
    with open(OUT / "TableS11b_coverage_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["quantity", "value", "note"])
        w.writerows(summary)

    print(f"  mapped: {len(mapped)} (manuscript: 89)")
    print(f"  targeted among the mapped: {len(targeted_mapped)} (manuscript: 12 of 49)")
    print(f"  detected in >=1 dataset: {n_any_evidence} (manuscript: 35); by a detection call alone: {n_any_study}")
    for r in rows_out:
        if r[1]:
            print(f"  {r[1]} ({r[2]}): OMV {r[6]}/{r[7]}/{r[8]} (T1/9a5c/Fb7), "
                  f"studies {r[-2]}, module '{r[-3]}'")
    print(f"\nwrote TableS11a_omics_evidence.tsv ({len(rows_out)} rows), TableS11b_coverage_summary.tsv")


if __name__ == "__main__":
    main()
