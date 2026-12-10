#!/bin/bash
#SBATCH --job-name=pfam_nodes
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.out
#SBATCH --error=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026/logs/%x_%j.err
#
# Full Pfam annotation of the proteins that are nodes of the similarity networks (results/fig4/node_proteins.faa,
# made by scripts/fig4_conservation/12_node_pfam_prep.py): hmmscan against the whole Pfam-A, family GA cut-off.
# The proteome-wide hmmscan timed out earlier; the node set (~120 proteins) is small.
# Submit:  sbatch jobs/pfam_nodes.slurm
set -euo pipefail
ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
HMM=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin
PFAM=/mmfs1/thunder/scratch/o.rodriguesfeitosa/db/pfam/Pfam-A.hmm
cd "$ROOT"
"$HMM/hmmscan" --cpu "${SLURM_CPUS_PER_TASK:-8}" --cut_ga --noali -o /dev/null \
  --domtblout results/fig4/node_pfam.domtbl "$PFAM" results/fig4/node_proteins.faa
echo "domain hits: $(grep -vc '^#' results/fig4/node_pfam.domtbl)"
