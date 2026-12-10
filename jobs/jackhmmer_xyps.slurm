#!/bin/bash
#SBATCH --job-name=jackhmmer_xyps
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Iterative profile search (jackhmmer) of the Xyps against the 36 proteomes. No database to build.
# Submit:  sbatch jobs/jackhmmer_xyps.slurm      (never on the login node)
set -euo pipefail
export MAMBA_ROOT_PREFIX=/mmfs1/thunder/scratch/o.rodriguesfeitosa/micromamba
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate /mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_snake

cd /mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
python scripts/fig4_conservation/07b_jackhmmer_xyps.py --threads "${SLURM_CPUS_PER_TASK:-16}"
