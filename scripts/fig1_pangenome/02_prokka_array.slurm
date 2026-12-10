#!/bin/bash
#SBATCH --job-name=xf_prokka
#SBATCH --array=1-103          # <-- 103 = the primary curated set (data/primary_genome_accessions.txt)
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/prokka_%A_%a.out
#SBATCH --error=logs/prokka_%A_%a.err
#
# Run on: CCAST (NDSU), from your SCRATCH working directory — see GUIDE.md §0.
#   /mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
# NOT from $HOME: only ~43 GB free there, Prokka+Roary intermediates will blow past it.
#
# Usage: sbatch 02_prokka_array.slurm
#   Adjust --array if you're annotating the robustness set instead of the primary 103:
#   `ls xf_all_genomes/primary/*.fna | wc -l`

set -euo pipefail
mkdir -p logs

export MAMBA_ROOT_PREFIX=/mmfs1/thunder/scratch/o.rodriguesfeitosa/micromamba
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate xf_prokka || { echo "env xf_prokka missing — run scripts/setup_ccast_envs.sh"; exit 1; }

GENOME_DIR="xf_all_genomes/primary"
REF_TRAINING="temecula1.trn"   # built once, see below
OUTDIR="prokka_out"
mkdir -p "$OUTDIR"

# One-time (run once manually before submitting the array, not per-task):
#   prodigal -i xf_all_genomes/primary/GCF_000007245.1.fna -t temecula1.trn -p single
# GCF_000007245.1 is the Temecula1 reference — swap in whichever accession that is in your set.

FILES=("$GENOME_DIR"/*.fna)
FASTA="${FILES[$((SLURM_ARRAY_TASK_ID - 1))]}"
STRAIN=$(basename "$FASTA" .fna)

echo "Task $SLURM_ARRAY_TASK_ID -> $STRAIN"

prokka --kingdom Bacteria --genus Xylella --species fastidiosa \
  --locustag "$STRAIN" --prefix "$STRAIN" \
  --prodigaltf "$REF_TRAINING" \
  --outdir "$OUTDIR/$STRAIN" \
  --cpus "$SLURM_CPUS_PER_TASK" \
  --force \
  "$FASTA"

# NOTE: `--prodigaltf` requires Prokka >= 1.14. Check with `prokka --version` before the real
# run; if the loaded module is older, drop --prodigaltf and use `--proteins Temecula1.gbk`
# instead (a trusted-protein GenBank file for the reference strain) to get the same
# fragmentation fix.
