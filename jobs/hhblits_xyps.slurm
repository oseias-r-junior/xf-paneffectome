#!/bin/bash
#SBATCH --job-name=hhblits_xyps
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# HHblits layer for all Xyps (builds the HH-suite database of the 36 proteomes on the first run).
# Needs the env xf_hh:  micromamba create -y -n xf_hh -c conda-forge -c bioconda hhsuite mcl
# Submit:  sbatch jobs/hhblits_xyps.slurm      (never on the login node)
set -euo pipefail
export MAMBA_ROOT_PREFIX=/mmfs1/thunder/scratch/o.rodriguesfeitosa/micromamba
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate /mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_snake

cd /mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
python scripts/fig4_conservation/07_hhblits_xyps.py --threads "${SLURM_CPUS_PER_TASK:-16}"
