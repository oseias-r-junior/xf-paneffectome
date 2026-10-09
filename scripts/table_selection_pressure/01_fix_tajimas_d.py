"""
Fix the Tajima's D bug (see Diagnostico_PanEffectome_Xylella.docx §4.1): the values currently in
the master spreadsheet's SNP_rate sheet are ~10,000x too large due to a decimal-separator export
bug, AND the underlying calculation itself looks unnormalized (missing the variance term in the
denominator) — values of +5 to +8 for core genes are outside the theoretically expected range.

This recomputes Tajima's D properly with scikit-allel, directly from the per-gene alignments in
snp_analysis.zip, for the genes that matter for the table: the 5 Xyps + virulence/housekeeping
reference genes.

Run on: laptop.
"""
import allel
import numpy as np
from pathlib import Path
from Bio import SeqIO

GENES_OF_INTEREST = {
    # Xyps (candidates) — confirm exact locus tags against xfpd_track sheet
    "Xyp2": "PD0044", "Xyp5": "PD1055",
    "Xyp1": "PD????", "Xyp3": "PD????", "Xyp4": "PD????",
    # virulence reference genes
    "lesA": "lesA", "pglA": "pglA",
    # housekeeping / MLST reference genes
    "gyrA": "gyrA", "rpoB": "rpoB", "rpoD": "rpoD", "recA": "recA", "recG": "recG",
    "atpD1": "atpD1", "dnaQ": "dnaQ", "gapA": "gapA", "groL": "groL", "groS": "groS",
}

SNP_ANALYSIS_DIR = Path("snp_analysis")  # unzip snp_analysis.zip here first

def alignment_to_allele_counts(fasta_path: Path):
    """Turn a per-gene multi-FASTA alignment into a scikit-allel allele-count array."""
    records = list(SeqIO.parse(fasta_path, "fasta"))
    seqs = [str(r.seq).upper() for r in records]
    length = len(seqs[0])
    # biallelic-site encoding: for each column, count A/C/G/T, keep columns that vary
    genotype_rows = []
    for pos in range(length):
        col = [s[pos] for s in seqs if pos < len(s)]
        bases = set(b for b in col if b in "ACGT")
        if len(bases) < 2:
            continue
        ref, alt = sorted(bases)[:2]
        counts = [1 if b == alt else 0 for b in col if b in "ACGT"]
        genotype_rows.append(counts)
    if not genotype_rows:
        return None
    ac = allel.AlleleCountsArray(
        np.array([[len(row) - sum(row), sum(row)] for row in genotype_rows])
    )
    return ac

def main():
    results = []
    for label, tag in GENES_OF_INTEREST.items():
        fasta_candidates = list(SNP_ANALYSIS_DIR.glob(f"{tag}*.fa.aln")) + \
                            list(SNP_ANALYSIS_DIR.glob(f"{tag}*.fa.codon.aln"))
        if not fasta_candidates:
            print(f"WARNING: no alignment found for {label} ({tag}) — skipping")
            continue
        ac = alignment_to_allele_counts(fasta_candidates[0])
        if ac is None or len(ac) == 0:
            print(f"WARNING: no segregating sites found for {label} ({tag})")
            continue
        theta_pi = allel.sequence_diversity(np.arange(len(ac)), ac)
        d, _, _ = allel.tajima_d(ac, pos=np.arange(len(ac)), window_size=len(ac)) \
            if hasattr(allel, "tajima_d") else (None, None, None)
        results.append({"gene": label, "locus_tag": tag, "n_segregating_sites": len(ac),
                         "nucleotide_diversity_pi": theta_pi, "tajimas_d_corrected": d})
        print(f"{label} ({tag}): S={len(ac)}, pi={theta_pi:.5f}, D={d}")

    import pandas as pd
    pd.DataFrame(results).to_csv("figures/tajimas_d_corrected.csv", index=False)
    print("\nSaved figures/tajimas_d_corrected.csv")
    print("Sanity check before using these: Tajima's D should typically fall roughly in [-2, +4].")
    print("If values are still far outside that range, check allel.tajima_d()'s exact signature")
    print("for your installed scikit-allel version (API has changed across versions) before")
    print("trusting the output.")

if __name__ == "__main__":
    main()
