"""
Before extending the conservation analysis, find out which species effectors_network.ipynb
already queried for PD0044 (Xyp2), PD1055, PD1905 — IMG/M and UniProt calls in that notebook are
programmatic, so the actual species list lives in the API responses, not hardcoded in the code.

This script re-parses any cached IMG/M / UniProt result files the notebook already wrote to disk
(e.g. gene_product_taxid_list.csv, species_tax_ids.csv, exportdata.txt — filenames taken from the
notebook's own code) if you still have them from the original run.

Run on: laptop.
"""
import pandas as pd
from pathlib import Path

CANDIDATE_FILES = [
    "species_tax_ids.csv",
    "gene_product_taxid_list.csv",
    "exportdata.txt",
    "PD0044_similarity_matrix.csv",
]

def main():
    found_any = False
    for fname in CANDIDATE_FILES:
        p = Path(fname)
        if p.exists():
            found_any = True
            print(f"Found {fname}:")
            try:
                df = pd.read_csv(p, sep=None, engine="python")
                print(df.head(10).to_string())
                if "Genome Name" in df.columns or "taxid" in df.columns:
                    print("--- unique species/taxa in this file ---")
                    col = "Genome Name" if "Genome Name" in df.columns else "taxid"
                    print(df[col].unique())
            except Exception as e:
                print(f"  (could not parse as table: {e})")
    if not found_any:
        print("None of the expected cached files were found in the current directory.")
        print("You'll need to either re-run the relevant effectors_network.ipynb cells to")
        print("regenerate them, or manually curate species_list.csv from scratch (already")
        print("started, see that file) without cross-checking against the earlier IMG/M run.")

if __name__ == "__main__":
    main()
