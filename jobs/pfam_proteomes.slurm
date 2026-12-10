#!/bin/bash
#SBATCH --job-name=pfam_proteomes
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Proteome-wide Pfam scan: every protein of the 36 conservation proteomes against Pfam-A.
# This is what lets the network find homologs that the sequence search (BLAST) does not see.
# Needs results/fig4/all_proteomes.faa from 03_run_conservation.py and a hmmpress-ed Pfam-A.hmm.
# Submit:  sbatch jobs/pfam_proteomes.slurm        (never run it on the login node)
set -euo pipefail

ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
HMM=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin
PFAM=/mmfs1/thunder/scratch/o.rodriguesfeitosa/db/pfam/Pfam-A.hmm

cd "$ROOT"
test -s results/fig4/all_proteomes.faa || { echo "missing results/fig4/all_proteomes.faa (run 03 first)"; exit 1; }
test -s "${PFAM}.h3m" || { echo "Pfam-A.hmm is not hmmpress-ed"; exit 1; }
echo "proteins to scan: $(grep -c '^>' results/fig4/all_proteomes.faa)"

"$HMM/hmmscan" --cpu "${SLURM_CPUS_PER_TASK:-16}" --cut_ga --noali -o /dev/null \
  --domtblout results/fig4/pfam_proteomes.domtbl "$PFAM" results/fig4/all_proteomes.faa

echo "done: $(grep -vc '^#' results/fig4/pfam_proteomes.domtbl) domain hits"
