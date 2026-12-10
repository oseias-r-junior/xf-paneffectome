#!/bin/bash
#SBATCH --job-name=domain_layer
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Domain layer: the Pfam HMMs found in the Xyps (Patatin, Histone_HNS, FKBP_N, FKBP_C, Slp) searched against the 36
# proteomes with the family's GA cut-off. Replaces the proteome-wide hmmscan that timed out (only 5 HMMs are needed
# for domain-based discovery); full Pfam annotation is done later for the network nodes only.
# Submit:  sbatch jobs/domain_layer.slurm
set -euo pipefail
ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
HMM=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin
PFAM=/mmfs1/thunder/scratch/o.rodriguesfeitosa/db/pfam/Pfam-A.hmm
cd "$ROOT"
printf "Patatin\nHistone_HNS\nFKBP_N\nFKBP_C\nSlp\n" > results/fig4/xyp_pfam_names.txt
"$HMM/hmmfetch" -f "$PFAM" results/fig4/xyp_pfam_names.txt > results/fig4/xyp_pfam.hmm
grep -c '^NAME' results/fig4/xyp_pfam.hmm
"$HMM/hmmsearch" --cpu "${SLURM_CPUS_PER_TASK:-8}" --cut_ga --noali -o /dev/null \
  --domtblout results/fig4/domain_layer.domtbl results/fig4/xyp_pfam.hmm results/fig4/all_proteomes.faa
echo "domain hits: $(grep -vc '^#' results/fig4/domain_layer.domtbl)"
