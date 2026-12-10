from pathlib import Path
import pandas as pd

# ==========================================
# SETTINGS
# ==========================================

# 2026-09 update: this script was originally written for an unrelated Xanthomonas translucens
# ("Xtt") collaboration run on CCAST (NDSU HPC) — the old /mmfs1/.../thunder.home/... paths below
# and expected_nseq=113 were THAT project's values, not Xylella's. This paper has no institutional
# tie to NDSU, so it now runs on a rented cloud VM instead (see GUIDE.md §0), with paths relative
# to that VM's working directory and expected_nseq corrected to 103 (see data/README.md and
# data/primary_genome_accessions.txt for the confirmed Xylella primary genome set/count).

# Defaults preserve the original standalone behaviour — running `python 04a_build_core_xmfa.py`
# with no arguments works exactly as before. The optional flags exist so Snakemake (workflow/
# Snakefile) can drive this script with explicit paths instead of relying on the cwd.

import argparse

_p = argparse.ArgumentParser(description="Build a core-gene XMFA from Roary per-gene alignments.")
_p.add_argument("--panseq-dir", default="roary_out/pan_genome_sequences")
_p.add_argument("--presence-absence", default="roary_out/gene_presence_absence.csv")
_p.add_argument("--output-xmfa", default="core_genes_corrected.xmfa")
_p.add_argument("--expected-nseq", type=int, default=103,
                help="Number of genomes a gene must be present in to count as core. "
                     "103 = the Xylella primary set. Do NOT set this to 113 — that was the "
                     "unrelated Xanthomonas translucens project this script came from.")
_args = _p.parse_args()

panseq_dir = _args.panseq_dir

presence_absence = _args.presence_absence

output_xmfa = _args.output_xmfa

expected_nseq = _args.expected_nseq

# ==========================================
# LOAD GENE PRESENCE/ABSENCE TABLE
# ==========================================

df = pd.read_csv(
    presence_absence,
    low_memory=False
)

# ==========================================
# IDENTIFY STRAIN COLUMNS
# ==========================================

metadata_cols = 14

strain_columns = list(df.columns[metadata_cols:])

print(f"Detected {len(strain_columns)} strains")

# ==========================================
# BUILD LOCUS -> STRAIN MAP
# ==========================================

locus_to_strain = {}

for _, row in df.iterrows():

    for strain in strain_columns:

        value = row[strain]

        if pd.isna(value):
            continue

        # Sometimes multiple loci separated by tabs/semicolons
        loci = str(value).replace("\t", ";").split(";")

        for locus in loci:

            locus = locus.strip()

            if locus:
                locus_to_strain[locus] = strain

print(f"Mapped {len(locus_to_strain)} locus tags")

# ==========================================
# FIND ALIGNMENTS
# ==========================================

alignment_files = sorted(
    Path(panseq_dir).glob("*.fa.aln")
)

# ==========================================
# BUILD XMFA
# ==========================================

kept = 0
removed = 0

with open(output_xmfa, "w") as out:

    for aln_file in alignment_files:

        with open(aln_file) as f:

            lines = f.readlines()

        # Count sequences
        nseq = sum(
            1 for line in lines
            if line.startswith(">")
        )

        # Keep only complete/core genes
        if nseq != expected_nseq:

            removed += 1
            continue

        kept += 1

        for line in lines:

            if line.startswith(">"):

                locus = line.strip()[1:]

                strain = locus_to_strain.get(
                    locus,
                    locus
                )

                out.write(f">{strain}\n")

            else:
                out.write(line)

        out.write("=\n")

# ==========================================
# REPORT
# ==========================================

print(f"Core genes kept: {kept}")

print(f"Genes removed: {removed}")

print(f"XMFA written to: {output_xmfa}")
