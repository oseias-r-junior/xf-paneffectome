from pathlib import Path

# =========================
# SETTINGS
# =========================

# 2026-09 update: same correction as 04a_build_core_xmfa.py — this script's original
# /mmfs1/.../thunder.home/... path and expected_sequences=113 belong to the unrelated Xtt
# (Xanthomonas translucens) CCAST project this pipeline was copied from. Corrected for Xylella:
# relative path on the cloud VM (GUIDE.md §0), expected_sequences=103 (data/README.md).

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
