"""
Figure 4 — conservation of Xyp2/Xyp5 (and, to complete the set, PD0540/PD1168) across the
curated species list (species_list.csv).

This is a re-implementation of the same three-layer logic already in effectors_network.ipynb
(BLASTP via IMG/M -> Pfam/HMMER domain Jaccard -> TM-align structural similarity), written as a
standalone script so it can run against the new species list without needing IMG/M's web
interface each time. It is NOT a verbatim copy of your notebook (I only had partial visibility
into its cells) — re-check the exact thresholds below against effectors_network.ipynb before
trusting this over the original.

Thresholds matched to your Methods text: E-value <= 1e-10, percent identity >= 50%, bidirectional
coverage >= 65%, TM-score >= 0.5 for structural similarity.

Requires local BLAST+ (`makeblastdb`, `blastp`) and HMMER (`hmmscan`) — both have aarch64 builds,
safe to run on the laptop. TM-align itself is a small C++ binary; check for an aarch64 build or
compile from source (trivial, single-file C++) if the conda package doesn't resolve.

Run on: laptop.
"""
import subprocess
import pandas as pd
from pathlib import Path

SPECIES_LIST = "species_list.csv"
TARGETS = {"Xyp2": "PD0044", "Xyp5": "PD1055", "Xyp1": "PD????", "Xyp3": "PD????", "Xyp4": "PD????"}
# TODO: fill in the real PD locus tags for Xyp1/3/4, and for the two still missing from the
# original conservation run (PD0540, PD1168) — cross-check against xfpd_track sheet.

EVALUE_CUTOFF = 1e-10
IDENTITY_CUTOFF = 50.0
COVERAGE_CUTOFF = 65.0
TM_SCORE_CUTOFF = 0.5

def run_blastp(query_fasta: str, subject_db: str, out_tsv: str):
    cmd = [
        "blastp", "-query", query_fasta, "-db", subject_db,
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qlen slen evalue bitscore",
        "-evalue", str(EVALUE_CUTOFF), "-out", out_tsv,
    ]
    subprocess.run(cmd, check=True)

def filter_blast_hits(tsv_path: str) -> pd.DataFrame:
    cols = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
            "qlen", "slen", "evalue", "bitscore"]
    df = pd.read_csv(tsv_path, sep="\t", names=cols)
    df["qcov"] = df["length"] / df["qlen"] * 100
    df["scov"] = df["length"] / df["slen"] * 100
    filtered = df[
        (df["pident"] >= IDENTITY_CUTOFF)
        & (df["qcov"] >= COVERAGE_CUTOFF)
        & (df["scov"] >= COVERAGE_CUTOFF)
    ]
    return filtered

def main():
    species = pd.read_csv(SPECIES_LIST)
    print(f"Loaded {len(species)} species across {species['niche_category'].nunique()} niche categories")
    # 2026-09: species_list.csv now holds the real 26-species IMG/ER list, classified into the
    # manuscript's six actual niche categories (patogenos_de_plantas, simbiontes_de_plantas,
    # endofitos_de_plantas, bacterias_de_solo, patogenos_humanos, bacterias_de_inseto), replacing
    # the earlier 4-category/12-species placeholder. Rows needing Oseias's decision before use are
    # in the `flag` column (DUAL_NATURE, NEEDS_DECISION, etc.) rather than a generic TO_CONFIRM —
    # check those explicitly, since they include real ambiguities (self-species circularity for
    # the two Xylella rows, a thin bacterias_de_inseto category, ambiguous sister-species/lab-
    # reference rows) that need a human call, not just a data lookup.
    flagged = species[species["flag"].notna()]
    print(f"Rows flagged for review: {len(flagged)} / {len(species)}")
    if len(flagged):
        print(flagged[["species", "flag"]].to_string(index=False))
    print("\nNEXT STEPS (manual, one-time setup, not scripted here):")
    print("  0. Resolve the flagged rows above with Oseias before running BLAST (drop/keep the")
    print("     two self-species Xylella rows and the sister-species row; decide whether to add")
    print("     a 2nd insect-associated species; confirm Stenotrophomonas maltophilia's category).")
    print("  1. Download proteomes for every remaining species in species_list.csv (NCBI datasets")
    print("     CLI, same tool as fig1's genome download).")
    print("  2. makeblastdb -in <species_proteome>.faa -dbtype prot -out <species>_db")
    print("  3. For each Xyp target, run run_blastp() against every species DB, then")
    print("     filter_blast_hits() on the result.")
    print("  4. hmmscan --domtblout <out> Pfam-A.hmm <xyp>.faa   for the Pfam layer")
    print("  5. TM-align <xyp_model.pdb> <hit_model.pdb>   for the structural layer (only for")
    print("     hits that already have or can get an AlphaFold/ESMFold model)")
    print("\nThis script intentionally stops at the orchestration level — the actual BLAST/HMMER/")
    print("TM-align calls depend on where you land your downloaded proteomes and models.")

if __name__ == "__main__":
    main()
