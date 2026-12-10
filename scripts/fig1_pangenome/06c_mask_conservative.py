from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
from collections import Counter

# =========================
# RECOMBINATION THRESHOLD
# =========================

# Defaults preserve the original standalone behaviour; flags let workflow/Snakefile drive it.
import argparse

_p = argparse.ArgumentParser(description="Mask only long, recurrent recombinant regions.")
_p.add_argument("--alignment", default="cfml_xmfa.ML_sequence.fasta")
_p.add_argument("--recomb", default="cfml_xmfa.importation_status.txt")
_p.add_argument("--output", default="xmfa_conservative_masked.aln")
# Thresholds. By default BOTH are derived from this dataset's own ClonalFrameML output (75th
# percentile), which is the defensible choice: 1000 bp / 2 events were constants inherited from a
# different organism's project and carry no meaning here. Pass explicit --min-* values to override
# (e.g. to reproduce the earlier run).
_p.add_argument("--length-percentile", type=float, default=75.0,
                help="Percentile of the recombination EVENT LENGTH distribution [default: 75].")
_p.add_argument("--recurrence-percentile", type=float, default=75.0,
                help="Percentile of the PER-SITE RECURRENCE distribution [default: 75].")
_p.add_argument("--min-recomb-length", type=int, default=None,
                help="Explicit length cutoff in bp; overrides --length-percentile.")
_p.add_argument("--min-event-count", type=int, default=None,
                help="Explicit recurrence cutoff; overrides --recurrence-percentile.")
_p.add_argument("--thresholds-out", default=None,
                help="Optional TSV recording the thresholds actually used.")
_p.add_argument("--keep-ids", default=None, help=(
    "File with one real genome ID per line (e.g. data/primary_genome_accessions.txt). "
    "STRONGLY RECOMMENDED: ClonalFrameML's ML_sequence.fasta contains reconstructed ANCESTRAL "
    "sequences for internal tree nodes alongside the real genomes. Without this filter they are "
    "written to the masked alignment and the downstream tree treats ancestral reconstructions as "
    "if they were extra taxa."))
_args = _p.parse_args()

# Resolved after the recombination table is loaded (they may be percentiles of it).
MIN_RECOMB_LENGTH = None
MIN_EVENT_COUNT = None

# =========================
# INPUT FILES
# =========================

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

alignment_length = len(records[0].seq)

print(f"Alignment length: {alignment_length}")

# =========================
# LOAD RECOMBINATION REGIONS
# =========================

recomb_df = pd.read_csv(
    recomb_file,
    sep=r"\s+"
)

# =========================
# DERIVE THRESHOLDS FROM THIS DATASET
# =========================
# Both cutoffs come from the empirical distributions in this run's own importation_status file,
# unless explicitly overridden. Recurrence is measured the same way 06a_distribution_analyzer.py
# measures it: how many events cover each affected site, counted over sites that any event covers.

import numpy as np

_lengths = (recomb_df["End"].astype(int) - recomb_df["Beg"].astype(int) + 1).values

if _args.min_recomb_length is not None:
    MIN_RECOMB_LENGTH = int(_args.min_recomb_length)
    _len_src = "explicit"
else:
    MIN_RECOMB_LENGTH = int(np.percentile(_lengths, _args.length_percentile))
    _len_src = f"p{_args.length_percentile:g} of event lengths"

# IMPORTANT: the recurrence distribution is measured over the events that SURVIVE the length
# filter, not over all events. The two cutoffs compound, so taking p75 of the unfiltered coverage
# and then applying it to the filtered coverage is far more stringent than "p75" suggests — in
# testing that combination masked zero sites. Measuring both on the same (filtered) population is
# the self-consistent reading of "75th percentile of this dataset".
# Note this differs from 06a_distribution_analyzer.py, which reports recurrence over ALL events;
# its p75 is therefore not directly comparable to the value used here.
_kept = recomb_df[(recomb_df["End"].astype(int) - recomb_df["Beg"].astype(int) + 1)
                  >= MIN_RECOMB_LENGTH]
_cov = Counter()
for _, _r in _kept.iterrows():
    for _pos in range(int(_r["Beg"]) - 1, int(_r["End"])):
        _cov[_pos] += 1

if _args.min_event_count is not None:
    MIN_EVENT_COUNT = int(_args.min_event_count)
    _rec_src = "explicit"
elif not _cov:
    MIN_EVENT_COUNT = 1
    _rec_src = "no events survived the length filter"
else:
    MIN_EVENT_COUNT = max(1, int(np.percentile(list(_cov.values()),
                                               _args.recurrence_percentile)))
    _rec_src = (f"p{_args.recurrence_percentile:g} of per-site recurrence "
                f"among events >= {MIN_RECOMB_LENGTH} bp")

print(f"\nEvents: {len(_lengths)} total, {len(_kept)} >= {MIN_RECOMB_LENGTH} bp "
      f"| length median={np.median(_lengths):.0f} max={_lengths.max()} "
      f"| sites covered by surviving events={len(_cov)}")
print(f"MIN_RECOMB_LENGTH = {MIN_RECOMB_LENGTH} bp   ({_len_src})")
print(f"MIN_EVENT_COUNT   = {MIN_EVENT_COUNT}        ({_rec_src})")

if _args.thresholds_out:
    with open(_args.thresholds_out, "w") as _fh:
        _fh.write("parameter\tvalue\tsource\n")
        _fh.write(f"min_recomb_length\t{MIN_RECOMB_LENGTH}\t{_len_src}\n")
        _fh.write(f"min_event_count\t{MIN_EVENT_COUNT}\t{_rec_src}\n")
        _fh.write(f"n_events_total\t{len(_lengths)}\t-\n")
        _fh.write(f"n_events_passing_length\t{len(_kept)}\t-\n")
        _fh.write(f"sites_covered_by_passing_events\t{len(_cov)}\t-\n")
    print(f"Thresholds recorded in {_args.thresholds_out}")

# =========================
# COUNT RECOMBINATION EVENTS
# =========================

recomb_counter = Counter()

for _, row in recomb_df.iterrows():

    start = int(row["Beg"])
    end = int(row["End"])

    length = end - start + 1

    # Skip short recombination events
    if length < MIN_RECOMB_LENGTH:
        continue

    # ClonalFrameML positions are usually 1-based
    for pos in range(start - 1, end):
        recomb_counter[pos] += 1

# =========================
# FILTER POSITIONS
# =========================

recomb_positions = {
    pos
    for pos, count in recomb_counter.items()
    if count >= MIN_EVENT_COUNT
}

print(f"Recombinant positions removed: {len(recomb_positions)}")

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
        seq[i]
        for i in keep_positions
    )

    record.seq = Seq(filtered_seq)

    new_records.append(record)

# =========================
# SAVE OUTPUT
# =========================

with open(output_alignment, "w") as out_handle:
    SeqIO.write(new_records, out_handle, "fasta")

print(f"Saved: {output_alignment}")
