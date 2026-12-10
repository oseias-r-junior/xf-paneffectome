from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
from collections import Counter

# =========================
# INPUT FILES
# =========================

# Defaults preserve the original standalone behaviour; the flags let workflow/Snakefile pass
# explicit paths (and, importantly, one CONSISTENT ClonalFrameML prefix — see
# NOTES_recombination_scripts.md point 3 about the cfml_output vs cfml_xmfa mismatch).
import argparse

_p = argparse.ArgumentParser(description="Mask ALL ClonalFrameML-inferred recombinant sites.")
_p.add_argument("--alignment", default="cfml_xmfa.ML_sequence.fasta")
_p.add_argument("--recomb", default="cfml_xmfa.importation_status.txt")
_p.add_argument("--output", default="xmfa_full_masked.aln")
_p.add_argument("--keep-ids", default=None, help=(
    "File with one real genome ID per line (e.g. data/primary_genome_accessions.txt). "
    "STRONGLY RECOMMENDED: ClonalFrameML's ML_sequence.fasta contains reconstructed ANCESTRAL "
    "sequences for internal tree nodes alongside the real genomes. Without this filter they are "
    "written to the masked alignment and the downstream tree treats ancestral reconstructions as "
    "if they were extra taxa."))
_args = _p.parse_args()

alignment_file = _args.alignment
recomb_file = _args.recomb

output_alignment = _args.output

# =========================
# LOAD ALIGNMENT
# =========================

records = list(SeqIO.parse(alignment_file, "fasta"))
print(f"Sequences in {alignment_file}: {len(records)}")

# -------------------------
# Drop reconstructed ancestral (internal-node) sequences
# -------------------------
if _args.keep_ids:
    wanted = {ln.strip() for ln in open(_args.keep_ids) if ln.strip()}
    kept = [r for r in records if r.id in wanted]
    dropped = len(records) - len(kept)
    missing = wanted - {r.id for r in kept}
    print(f"Keeping {len(kept)} real genomes; dropped {dropped} internal-node sequences.")
    if missing:
        raise SystemExit(
            f"ERROR: {len(missing)} expected genomes are absent from the alignment, e.g. "
            f"{sorted(missing)[:5]}. Refusing to continue — the IDs in --keep-ids do not match "
            f"the sequence names ClonalFrameML produced."
        )
    records = kept
else:
    print("WARNING: --keep-ids not given. If this alignment came from ClonalFrameML, ancestral "
          "node sequences are still present and will be treated as taxa by the tree builder.")

seq_names = [r.id for r in records]
seqs = [list(str(r.seq)) for r in records]

alignment_length = len(seqs[0])

print(f"Alignment length: {alignment_length}")

# =========================
# LOAD RECOMBINATION REGIONS
# =========================

recomb_df = pd.read_csv(
    recomb_file,
    sep=r"\s+"
)

# Expected:
# column 0 = branch/node
# column 1 = start
# column 2 = end

recomb_positions = set()

for _, row in recomb_df.iterrows():

    start = int(row["Beg"])
    end = int(row["End"])

    for pos in range(start - 1, end):
        recomb_positions.add(pos)

print(f"Recombinant positions: {len(recomb_positions)}")

# =========================
# KEEP ONLY NONRECOMBINANT SITES
# =========================

keep_positions = [
    i for i in range(alignment_length)
    if i not in recomb_positions
]

print(f"Nonrecombinant positions kept: {len(keep_positions)}")

# =========================
# BUILD NEW ALIGNMENT
# =========================

new_records = []

for record in records:

    seq = str(record.seq)

    filtered_seq = "".join(
        seq[i] for i in keep_positions
    )

    record.seq = Seq(filtered_seq)

    new_records.append(record)

# =========================
# SAVE OUTPUT
# =========================

with open(output_alignment, "w") as out_handle:
    SeqIO.write(new_records, out_handle, "fasta")

print(f"Saved: {output_alignment}")



