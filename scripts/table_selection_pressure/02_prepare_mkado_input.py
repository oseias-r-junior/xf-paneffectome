"""
Prepare input for MKado (McDonald-Kreitman test) — the "neutral substitution" analysis.

MKado needs, per gene: (a) intraspecific polymorphism data (same per-gene alignments already
used for Tajima's D / dN-dS, in snp_analysis/), and (b) one outgroup divergence sequence.

Outgroup source: Comparative_pan_table.with_annotation.xlsx already includes X. citri 306,
X. albilineans (GPEPC73), and X. taiwanensis (PLS229) as outgroups — X. citri 306 is the
recommended default (most closely related non-fastidiosa Xanthomonas with a complete genome).

Run on: laptop. Read `mkado --help` / https://mkado.readthedocs.io before the real run — this is
a 2026 tool and I have not verified this exact input format against a live install.
"""
import pandas as pd
from pathlib import Path

COMPARATIVE_XLSX = "Comparative_pan_table.with_annotation.xlsx"
OUTGROUP_COLUMN = "xcitri_306_Brazil"
SNP_ANALYSIS_DIR = Path("snp_analysis")
OUT_DIR = Path("mkado_input")

GENES_OF_INTEREST = [
    "PD0044", "PD1055",  # Xyp2, Xyp5 — confirm exact tags
    "lesA", "pglA", "gyrA", "rpoB", "rpoD", "recA", "recG",
    "atpD1", "dnaQ", "gapA", "groL", "groS",
]

def main():
    OUT_DIR.mkdir(exist_ok=True)
    comp = pd.read_excel(COMPARATIVE_XLSX)
    gene_col = comp.columns[0]  # "Gene Family"

    missing_outgroup = []
    for gene in GENES_OF_INTEREST:
        match = comp[comp[gene_col].astype(str).str.contains(gene, na=False)]
        if len(match) == 0 or pd.isna(match[OUTGROUP_COLUMN].iloc[0]):
            missing_outgroup.append(gene)
            continue
        # match[OUTGROUP_COLUMN] presumably holds a locus tag or presence marker, not a raw
        # sequence — you'll likely need one more lookup step to fetch the actual X. citri 306
        # protein/CDS sequence for that ortholog (e.g. from NCBI by locus tag, or from a
        # pre-downloaded X. citri 306 genome + its own Prokka/annotation).
        print(f"{gene}: found in Comparative_pan_table, outgroup value = {match[OUTGROUP_COLUMN].iloc[0]}")

    if missing_outgroup:
        print(f"\nNo X. citri 306 ortholog found in Comparative_pan_table for: {missing_outgroup}")
        print("These genes may need a different outgroup (X. albilineans or X. taiwanensis, both")
        print("also present in that spreadsheet) or a fresh BLAST against X. citri 306's proteome.")

    print(f"\nPer-gene polymorphism alignments expected in {SNP_ANALYSIS_DIR}/ (from snp_analysis.zip).")
    print("Once outgroup sequences are resolved, assemble MKado's expected input format per its")
    print("docs (likely: one FASTA per gene with polymorphism sequences + a tagged outgroup")
    print("sequence, or two separate FASTA files — confirm exact format before running).")

if __name__ == "__main__":
    main()
