#!/bin/bash
#SBATCH --job-name=map421
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Anchors the 421 Xyps (original Roary run) onto the CCAST Roary re-run. Needs BLAST+ (tblastn, makeblastdb), pandas, openpyxl in PY's env,
# and effector_candidates_main_tables/XNP_pipeline.xlsx copied to the project root (scp from the laptop).
# Submit: sbatch jobs/map_candidates_new_roary.slurm
set -euo pipefail
ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
PY=${PY:-python3}
cd "$ROOT"
$PY scripts/fig1_pangenome/19_map_candidates_to_new_roary.py \
    --xlsx effector_candidates_main_tables/XNP_pipeline.xlsx --roary-dir roary_out --threads "${SLURM_CPUS_PER_TASK:-8}"
