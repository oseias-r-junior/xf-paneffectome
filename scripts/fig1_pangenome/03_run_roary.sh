#!/usr/bin/env bash
# Run on: CCAST (see GUIDE.md §0). Request a full node — this is the heaviest step in the whole
# pipeline — and run it from SCRATCH, not $HOME (only ~43 GB free in home; Roary's per-gene
# alignments and BLAST intermediates will exceed that and kill the run mid-flight).
#   cd /mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
#   srun --cpus-per-task=16 --mem=64G --time=12:00:00 --pty bash
#   then run this script interactively, or wrap it in an sbatch script the same way.
#
# Roary runs from an Apptainer image because the Bioconda package is currently unsolvable
# (see scripts/setup_ccast_envs.sh). Image: roary_3.13.0.sif, built by that script.
set -euo pipefail

SIF="${ROARY_SIF:-/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/roary_3.13.0.sif}"
module load apptainer/1.4.4 2>/dev/null || command -v apptainer >/dev/null 2>&1 \
  || { echo "apptainer not found — 'module avail apptainer'"; exit 1; }
[ -s "$SIF" ] || { echo "missing $SIF — run scripts/setup_ccast_envs.sh"; exit 1; }

GFF_DIR="${1:-prokka_out}"
OUTDIR="${2:-roary_out}"
rm -rf "$OUTDIR"   # Roary refuses to overwrite an existing output directory

# The harmless perl locale warnings are silenced by the two exports.
apptainer exec --bind /mmfs1 --env LC_ALL=C --env LANG=C "$SIF" \
  roary -e --mafft -p "${SLURM_CPUS_PER_TASK:-16}" \
  -i 80 -cd 100 -z -s -ap \
  -f "$OUTDIR" \
  "$GFF_DIR"/*/*.gff

# Flags match the original manuscript's methodology (-i 80 -cd 100 -e -n -z -s -ap) so the new
# run is comparable to the 421-candidate result already obtained from the 103-genome set.
#
# Key outputs used downstream:
#   $OUTDIR/core_gene_alignment.aln     (if you go the concatenated-alignment ClonalFrameML route)
#   $OUTDIR/pan_genome_sequences/*.fa.aln   (per-gene alignments — input to 04_build_core_xmfa.py)
#   $OUTDIR/gene_presence_absence.csv   (input to 04_build_core_xmfa.py and 08_filtering_funnel_plot.py)
