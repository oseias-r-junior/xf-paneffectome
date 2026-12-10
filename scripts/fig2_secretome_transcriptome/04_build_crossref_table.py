#!/usr/bin/env python3
"""Figure 2B — build the standardised cross-reference table from the published supplementary data.

One adapter per study, because every publisher's supplementary table is shaped differently.
Everything collapses into one long TSV:

    study · year · kind · strain · locus_tag · detected · evidence · source_file · extraction

`detected` is always 0/1. `evidence` records WHY (the column and threshold used), so a reviewer —
or you, in six months — can see what "detected" meant for each source instead of trusting a 1.

SOURCE INVENTORY (verified 2026-10 by scanning every file in data/public_datasets/)
------------------------------------------------------------------------------------
Usable, structured (Excel) — these are the ones this script parses:

  Chen 2019      mbt213512-sup-0007-datasets2.xlsx     2091 PD tags, genome-wide RNA-seq
  Ruf 2025       jev270102-sup-0002-supdata1.xlsx      1106 rows, EV proteome, occurrence counts
  Feitosa 2019   PHYTO-03-19-0083-R.st{1,2,3}.xlsx     ~125 proteins each (Temecula1 / 9a5c / Fb7)
  de Souza 2020  Supplementary Tables -- Souza et al.xlsx   S1 cellular (1050), S2 secreted (36)
  Mendes 2016    Data_Sheet_3.XLSX                     ORFs_description, 38 tags

PDF-only sources are NOT parsed here. Scanning found locus tags in several of them
(phyto-07-12-0146-re3.pdf: 446 PD; 41598_2016_BFsrep18598_MOESM1_ESM.pdf: 60 PD;
microorganisms-11-02755-v2.pdf: 87 XF) but pdfplumber detected NO ruled tables in those files,
so the tags sit in running text or borderless layouts. A regex sweep would also capture tags
mentioned in Introduction/Discussion that were never actually detected, silently inflating the
heatmap. Those sources need either a publisher-provided Excel or manual transcription — see
--list-pdf-candidates.

TWO DETECTION CRITERIA ARE JUDGEMENT CALLS. Both are flagged in the output and configurable:
  * Chen 2019 is genome-wide, so "present in the table" means nothing. Default: expressed if
    RPKM > 0 in either condition. --chen-criterion de instead marks differential expression
    (qValue < 0.05), which is a different and much stronger claim.
  * Ruf 2025 reports occurrence counts across replicates. Default: detected if OMV_untr_occ > 0
    (586 of 1105 proteins). Raise with --ruf-min-occ for a stricter replicate requirement.
"""
import argparse
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import pandas as pd

DATA = Path("data/public_datasets")
OUT = Path("qc/fig2/crossref_long.tsv")
TAG = re.compile(r'\b(PD|XF)_?(\d{3,4})\b')


def norm_tag(text) -> str | None:
    """PD_0898, PD0898, 'gpmA PD_0898' -> PD0898. Returns None when no tag is present."""
    m = TAG.search(str(text))
    return f"{m.group(1)}{int(m.group(2)):04d}" if m else None


def rows_from(df, tag_col, kind, study, year, strain, detected_mask, evidence, src):
    out = []
    for i, raw in df[tag_col].items():
        t = norm_tag(raw)
        if not t:
            continue
        out.append(dict(study=study, year=year, kind=kind, strain=strain, locus_tag=t,
                        detected=int(bool(detected_mask.loc[i])), evidence=evidence,
                        source_file=src, extraction="excel"))
    return out


# ---------------------------------------------------------------------------------------------
# Adapters
# ---------------------------------------------------------------------------------------------
def chen2019(criterion):
    f = DATA / "mbt213512-sup-0007-datasets2.xlsx"
    d = pd.read_excel(f, "Sheet1")
    if criterion == "de":
        mask = pd.to_numeric(d["qValue PD2 vs 2Ca"], errors="coerce") < 0.05
        ev = "qValue PD2 vs 2Ca < 0.05 (differentially expressed)"
    else:
        mask = ((pd.to_numeric(d["RPKM PD2"], errors="coerce").fillna(0) > 0) |
                (pd.to_numeric(d["RPKM 2Ca"], errors="coerce").fillna(0) > 0))
        ev = "RPKM > 0 in PD2 or 2Ca (expressed)"
    return rows_from(d, "Synonym", "transcriptome", "Chen", 2019, "Temecula1", mask, ev, f.name)


def tag_column(d):
    """The column holding the most locus tags. Sheet layouts differ even within one file."""
    counts = {c: d[c].astype(str).str.contains(TAG, na=False).sum() for c in d.columns}
    best = max(counts, key=counts.get)
    return best if counts[best] else None


def ruf2025(min_occ):
    f = DATA / "jev270102-sup-0002-supdata1.xlsx"
    out = []
    # Sheet names and columns differ between the Xff and Xfp tables; resolve both dynamically and
    # keep going if one sheet is shaped unexpectedly, rather than losing the whole study.
    for sheet, strain in [("Table S1A Xff", "Temecula1"), ("Table S1B Xfp", "De Donno")]:
        try:
            d = pd.read_excel(f, sheet)
        except Exception as e:
            print(f"      Ruf: sheet '{sheet}' unreadable ({type(e).__name__})")
            continue
        col = tag_column(d)
        if col is None:
            print(f"      Ruf: sheet '{sheet}' has no locus-tag column, skipped")
            continue
        occ = next((c for c in d.columns if "occ" in str(c).lower() and "untr" in str(c).lower()),
                   None)
        if occ is None:
            mask = pd.Series(True, index=d.index)
            ev = f"listed in '{sheet}' (no occurrence column found)"
        else:
            mask = pd.to_numeric(d[occ], errors="coerce").fillna(0) >= min_occ
            ev = f"{occ} >= {min_occ}"
        out += rows_from(d, col, "extracellular_vesicles", "Ruf", 2025, strain, mask, ev, f.name)
    return out


def feitosa2019():
    out = []
    for n, strain in [(1, "Temecula1"), (2, "9a5c"), (3, "Fb7")]:
        f = DATA / f"PHYTO-03-19-0083-R.st{n}.xlsx"
        if not f.exists():
            continue
        d = pd.read_excel(f, header=1)          # row 0 is the table title, not a header
        col = tag_column(d)
        mask = pd.Series(True, index=d.index)   # every row in these tables IS a detected protein
        out += rows_from(d, col, "secretome", "Feitosa-Junior", 2019, strain, mask,
                         "listed in the paper's identified-protein table", f.name)
    return out


def souza2020():
    f = DATA / "public_unzipped/Supplementary Tables -- Souza et al.xlsx"
    if not f.exists():
        return []
    out = []
    for sheet, kind in [("Table S2 - Secreted", "secretome"), ("Table S1 - Cellular", "cellular")]:
        d = None
        # Header row position varies between the two sheets; take whichever offset finds tags.
        for hdr in (0, 1, 2):
            try:
                cand = pd.read_excel(f, sheet, header=hdr)
            except Exception:
                break
            if tag_column(cand):
                d = cand
                break
        if d is None:
            print(f"      de Souza: no locus-tag column in '{sheet}', skipped")
            continue
        mask = pd.Series(True, index=d.index)
        out += rows_from(d, tag_column(d), kind, "de Souza", 2020, "9a5c", mask,
                         f"listed in '{sheet}'", f.name)
    return out


def mendes2016():
    f = DATA / "public_unzipped/Data_Sheet_3.XLSX"
    if not f.exists():
        return []
    d = pd.read_excel(f, "ORFs_description", header=1)
    col = tag_column(d)
    mask = pd.Series(True, index=d.index)
    return rows_from(d, col, "secretome", "Mendes", 2016, "9a5c", mask,
                     "listed in ORFs_description", f.name)


def rpff_regulon():
    """Hand-transcribed from the article's main text — see the header of the TSV.

    All 62 rows are regulon members, so `detected` is 1 throughout and the direction of regulation
    is what distinguishes them. This is the only source carrying PD1905 (Xyp3), which is absent
    from every other dataset parsed here.
    """
    f = DATA / "manual" / "rpfF_regulon.tsv"
    if not f.exists():
        print("      rpfF regulon table absent (data/public_datasets/manual/rpfF_regulon.tsv)")
        return []
    d = pd.read_csv(f, sep="\t", comment="#")
    ratio = pd.to_numeric(d["ratio_mut_wt"], errors="coerce")
    out = []
    for i, r in d.iterrows():
        t = norm_tag(r["locus_tag"])
        if not t:
            continue
        direction = "repressed by RpfF" if ratio[i] > 1 else "activated by RpfF"
        out.append(dict(study="rpfF regulon", year=None, kind="transcriptome",
                        strain="Temecula1", locus_tag=t, detected=1,
                        evidence=f"fold change mut/WT = {ratio[i]:.2f}, p = {r['p_value']} "
                                 f"({direction})",
                        source_file=f.name, extraction="manual transcription"))
    return out


def xf_to_pd_map():
    """XF (9a5c) -> PD (Temecula1) from gene_dictionary.csv.

    This bridge is NOT optional. PD and XF are independent numbering systems — PD0044 and XF0044
    are unrelated genes — so studies keyed on 9a5c (Mendes 2016, de Souza 2020) cannot be compared
    with PD-keyed candidates without it. Omitting the translation silently returns zero overlap
    for those studies, which reads as "not detected" rather than "not comparable".

    The file is tab-separated despite the .csv extension, and the old_locus_tag fields hold
    multiple quoted tags per cell.
    """
    f = DATA / "gene_dictionary.csv"
    if not f.exists():
        print("      gene_dictionary.csv absent — 9a5c-keyed studies cannot be translated")
        return {}
    d = pd.read_csv(f, sep="\t", dtype=str, engine="python", on_bad_lines="skip")
    m = {}
    for _, r in d.iterrows():
        xfs = {norm_tag(t) for t in str(r.get("9a5c_old_locus_tags", "")).split()}
        pds = {norm_tag(t) for t in str(r.get("Temecula1_old_locus_tags", "")).split()}
        pds = {p for p in pds if p and p.startswith("PD")}
        if not pds:
            continue
        for xf in xfs:
            if xf and xf.startswith("XF"):
                m[xf] = sorted(pds)[0]
    print(f"      gene_dictionary: {len(m)} XF->PD pairs")
    return m


PDF_SOURCES = {
    "phyto-07-12-0146-re3.pdf": "446 PD tags, no ruled tables detected",
    "41598_2016_BFsrep18598_MOESM1_ESM.pdf": "60 PD tags, no ruled tables detected",
    "microorganisms-11-02755-v2.pdf": "87 XF tags, article PDF (not supplementary)",
    "mpmi-03-23-0027-r.pdf": "33 PD tags, article PDF",
}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--chen-criterion", choices=["expressed", "de"], default="expressed")
    p.add_argument("--ruf-min-occ", type=int, default=1)
    p.add_argument("--list-pdf-candidates", action="store_true")
    a = p.parse_args()

    if a.list_pdf_candidates:
        print("PDF sources carrying locus tags but no machine-readable tables:")
        for k, v in PDF_SOURCES.items():
            print(f"  {k:<46s} {v}")
        print("\nEach needs a publisher Excel or manual transcription to "
              "qc/fig2/manual/<study>.csv with columns locus_tag,detected.")
        return

    if not DATA.exists():
        sys.exit(f"Not found: {DATA}. Run from the repository root.")

    rows = []
    for name, fn in [("Chen 2019", lambda: chen2019(a.chen_criterion)),
                     ("Ruf 2025", lambda: ruf2025(a.ruf_min_occ)),
                     ("Feitosa-Junior 2019", feitosa2019),
                     ("de Souza 2020", souza2020),
                     ("Mendes 2016", mendes2016),
                     ("rpfF regulon", rpff_regulon)]:
        try:
            r = fn()
        except Exception as e:
            print(f"  {name:<22s} FAILED: {type(e).__name__}: {e}")
            continue
        rows += r
        n_det = sum(x["detected"] for x in r)
        print(f"  {name:<22s} {len(r):5d} rows, {n_det:5d} detected"
              + ("" if r else "   <- nothing parsed, check the file path"))

    if not rows:
        sys.exit("No rows parsed. Did you unzip the archives into data/public_datasets/"
                 "public_unzipped/ ? See --list-pdf-candidates.")

    df = pd.DataFrame(rows).drop_duplicates(
        subset=["study", "kind", "strain", "locus_tag"], keep="first")

    # Translate 9a5c (XF) tags to Temecula1 (PD) so every study shares one coordinate system.
    x2p = xf_to_pd_map()
    df["locus_tag_pd"] = df["locus_tag"].map(lambda t: t if t.startswith("PD") else x2p.get(t))
    n_xf = (~df["locus_tag"].str.startswith("PD")).sum()
    n_ok = df.loc[~df["locus_tag"].str.startswith("PD"), "locus_tag_pd"].notna().sum()
    if n_xf:
        print(f"      XF tags translated to PD: {n_ok}/{n_xf}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, sep="\t", index=False)

    print(f"\nUnique locus tags: {df['locus_tag'].nunique()} "
          f"({df[df.detected == 1]['locus_tag'].nunique()} with >=1 detection)")
    print(df.groupby(["study", "kind"])["detected"].agg(["size", "sum"]).to_string())
    print(f"\n-> {OUT}")
    print("\nNOTE: Chen 2019 and Ruf 2025 use judgement-call detection criteria "
          "(see the `evidence` column). Confirm both before the figure is final.")


if __name__ == "__main__":
    main()
