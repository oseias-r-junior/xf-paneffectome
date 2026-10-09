from pathlib import Path

# =========================
# SETTINGS
# =========================

# Alternative to 04a: simpler, keeps original FASTA headers instead of remapping locus tags to
# strain names. Same provenance note as 04a — adapted from an earlier project, so the genome count
# is a parameter (expected_sequences = 103 for this study) and paths are relative.

input_dir = "roary_out/pan_genome_sequences"

output_xmfa = "core_genes_only.xmfa"

expected_sequences = 103

# =========================
# FIND ALIGNMENTS
# =========================

alignment_files = sorted(
    Path(input_dir).glob("*.fa.aln")
)

kept = 0
removed = 0

# =========================
# BUILD XMFA
# =========================

with open(output_xmfa, "w") as outfile:

    for aln_file in alignment_files:

        # Count sequences
        nseq = 0

        with open(aln_file) as f:

            for line in f:
                if line.startswith(">"):
                    nseq += 1

        # Keep only core genes
        if nseq == expected_sequences:

            with open(aln_file) as f:
                outfile.write(f.read())

            outfile.write("\n=\n")

            kept += 1

        else:
            removed += 1

# =========================
# REPORT
# =========================

print(f"Core gene alignments kept: {kept}")
print(f"Non-core/incomplete alignments removed: {removed}")

print(f"XMFA saved: {output_xmfa}")
