#!/usr/bin/env python3
"""Do the Prokka gene-call differences (script 10) touch the genes that matter for the paper?

Script 10 shows that ~22% of official Temecula1 genes are not called identically by Prokka. That
only matters if those genes are in the effector funnel. This script reads every sheet of
XNP_pipeline.xlsx (all -> secreted -> ... -> mTP_cTP), pulls out the PDxxxx IDs wherever they are
(layout-agnostic: it regex-scans all cells), and reports, per funnel stage, how many of them Prokka
called identically / with a different start / not at all.

Why start differences matter here: signal peptides, transit peptides and NLS are read from the
N-terminus, so a shifted start can create or destroy a prediction.

Run from the project root, in the xf_snake env (pandas/openpyxl):
    python scripts/fig1_pangenome/11_check_candidates_vs_annotation.py \
        --xlsx data/XNP_pipeline.xlsx
Copy XNP_pipeline.xlsx to the cluster first (it is under effector_candidates_main_tables/).
"""
import argparse
import os
import re
import sys
from collections import Counter

import openpyxl

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PD_RE = re.compile(r"\bPD_?\d{4}\b")


def norm(pd_id):
    return pd_id.replace("PD_", "PD")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--table", default=os.path.join(REPO, "qc/annotation_vs_refseq_temecula1.tsv"))
    ap.add_argument("--genes", nargs="*", default=["PD0540", "PD0044", "PD1055", "PD1905", "PD1168"],
                    help="PD IDs to always list individually (known Xyp / network candidates)")
    a = ap.parse_args()

    cls, delta = {}, {}
    with open(a.table) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key = norm(f[0])
            cls[key] = "fragmented" if f[6].startswith("fragmented") else f[6]
            delta[key] = f[8]

    wb = openpyxl.load_workbook(a.xlsx, read_only=True, data_only=True)
    sheets = {}
    for ws in wb.worksheets:
        ids = set()
        for row in ws.iter_rows(values_only=True):
            for v in row:
                if isinstance(v, str):
                    ids.update(norm(m) for m in PD_RE.findall(v))
        sheets[ws.title] = ids

    order = ["identical", "start_differs_longer", "start_differs_shorter", "stop_differs", "fragmented", "missing"]
    print(f"{'stage':26s}{'PD ids':>7s}{'in table':>9s}  " + "  ".join(f"{k[:9]:>9s}" for k in order) + "   no_CDS")
    for name, ids in sheets.items():
        found = [i for i in ids if i in cls]
        c = Counter(cls[i] for i in found)
        print(f"{name:26s}{len(ids):7d}{len(found):9d}  " + "  ".join(f"{c[k]:9d}" for k in order)
              + f"   {len(ids) - len(found):6d}")
    print("\nno_CDS = PD ID in the sheet that has no official CDS in the table (pseudogene, or ID style differs).")

    # Every small stage (<= 30 IDs): list each gene that is not a clean match, or has no CDS at all.
    for name, ids in sheets.items():
        if len(ids) > 30:
            continue
        print(f"\nNot identical in '{name}':")
        for i in sorted(ids):
            c = cls.get(i, "no_official_CDS")
            if c != "identical":
                print(f"  {i:8s} {c:24s} delta_aa={delta.get(i, '-')}")

    print("\nKnown genes:")
    for g in a.genes:
        g = norm(g)
        print(f"  {g:8s} {cls.get(g, 'not in table')}  delta_aa={delta.get(g, '-')}")


if __name__ == "__main__":
    sys.exit(main())
