#!/bin/bash
#SBATCH --job-name=foldseek_tm
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Structure layer: every Xyp model (AlphaFold DB) against the AlphaFold proteome database, TM-align alignments,
# EXHAUSTIVE (no prefilter, so no species is missed by a hit cap). Needs jobs/foldseek_setup.sh run once.
# Submit:  sbatch jobs/foldseek_tm.slurm
set -euo pipefail
SCR=/mmfs1/thunder/scratch/o.rodriguesfeitosa
FS=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_foldseek/bin/foldseek
cd $SCR/xf_pangenome_2026
mkdir -p results/fig4/foldseek_local $SCR/foldseek_tmp
for m in data/conservation/af_models/AF-*-F1-model_v6.pdb; do
  acc=$(basename "$m" | cut -d- -f2)
  out=results/fig4/foldseek_local/${acc}.tsv
  [ -s "$out" ] && { echo "$acc: done"; continue; }
  echo "$acc: searching ($(date))"
  $FS easy-search "$m" $SCR/foldseek_db/afdb_proteome "$out" $SCR/foldseek_tmp/$acc \
      --alignment-type 1 --exhaustive-search 1 --tmscore-threshold 0.2 -e 1e9 --threads ${SLURM_CPUS_PER_TASK:-16} \
      --format-output "query,target,alntmscore,qtmscore,ttmscore,qcov,tcov,taxid,taxname,theader"
  rm -rf $SCR/foldseek_tmp/$acc
done
echo "all done ($(date))"
