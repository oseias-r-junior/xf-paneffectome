#!/bin/bash
#SBATCH --job-name=selpress5
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Tajima's D per subspecies, genome-wide null and conservation percentile, redone for FIVE subspecies
# (fastidiosa, multiplex, pauca, morus, sandyi) from data/strain_subspecies_final.tsv instead of the old three-clade file.
# Scripts 04, 05 and 08 already carry the five-clade CLADES list. dN/dS (script 06) does not depend on the
# subspecies and is NOT rerun.
#
# BEFORE SUBMITTING, check on the cluster (these paths come from the scripts' docstrings, not from a listing):
#   ls data/strain_subspecies_final.tsv roary_out/pan_genome_sequences | head
#   ls data/table_selection_pressure/snp_analysis/snp_analysis | head
# and set PY to a python that has numpy + pandas (+ scipy optional).
# Submit:  sbatch jobs/selection_pressure_5clades.slurm
set -euo pipefail
ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
PY=${PY:-python3}
cd "$ROOT"
mkdir -p qc/table_selection_pressure/prev_3clades
# keep the three-clade tables, do not overwrite them silently
for f in tajimas_d_by_clade tajimas_d_null_distribution tajimas_d_null_conservation conservation_percentile; do
  [ -f qc/table_selection_pressure/$f.tsv ] && cp -n qc/table_selection_pressure/$f.tsv qc/table_selection_pressure/prev_3clades/ || true
done
THREADS=${SLURM_CPUS_PER_TASK:-16}
ALN=data/table_selection_pressure/snp_analysis/snp_analysis

$PY scripts/table_selection_pressure/05_tajimas_d_genomewide_null.py --selftest || true
$PY scripts/table_selection_pressure/04_tajimas_d_by_clade.py --aln-dir "$ALN"
$PY scripts/table_selection_pressure/05_tajimas_d_genomewide_null.py \
    --roary-aln-dir roary_out/pan_genome_sequences --target-aln-dir "$ALN" --threads "$THREADS"
$PY scripts/table_selection_pressure/08_conservation_percentile.py
echo "done: $(ls -1 qc/table_selection_pressure/*.tsv | wc -l) tables in qc/table_selection_pressure"
