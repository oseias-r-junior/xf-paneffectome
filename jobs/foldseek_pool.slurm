#!/bin/bash
#SBATCH --job-name=foldseek_pool
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Structure layer: TM-align of every model of the candidate pool (data/conservation/af_models/pool) and of the
# four Xyp models against each other (all-vs-all, exhaustive, no prefilter).
# Needs jobs/foldseek_setup.sh run once (environment only; the database it downloads is not used here).
# Submit:  sbatch jobs/foldseek_pool.slurm
set -euo pipefail
SCR=/mmfs1/thunder/scratch/o.rodriguesfeitosa
FS=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_foldseek/bin/foldseek
cd $SCR/xf_pangenome_2026
Q=$SCR/foldseek_pool_in
rm -rf "$Q" $SCR/foldseek_tmp/pool; mkdir -p "$Q" $SCR/foldseek_tmp/pool
cp data/conservation/af_models/pool/*.pdb "$Q"/
cp data/conservation/af_models/pool_esm/*.pdb "$Q"/ 2>/dev/null || echo "no ESMFold models found"
cp data/conservation/af_models/AF-B2I673-F1-model_v6.pdb data/conservation/af_models/AF-B2I978-F1-model_v6.pdb \
   data/conservation/af_models/AF-B2I5M5-F1-model_v6.pdb data/conservation/af_models/AF-B2I5A4-F1-model_v6.pdb "$Q"/
echo "structures: $(ls $Q | wc -l)"
$FS easy-search "$Q" "$Q" results/fig4/pool_tmalign.tsv $SCR/foldseek_tmp/pool \
    --alignment-type 1 --exhaustive-search 1 --tmscore-threshold 0.0 -e 1e9 --threads ${SLURM_CPUS_PER_TASK:-8} \
    --format-output "query,target,alntmscore,qtmscore,ttmscore,qlen,tlen,qcov,tcov"
echo "pairs: $(wc -l < results/fig4/pool_tmalign.tsv)"
