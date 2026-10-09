#!/bin/bash
#SBATCH --job-name=xf_pangenome
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --partition=compute
#SBATCH --time=7-00:00:00
#SBATCH --output=${PROJECT_DIR}/logs/%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/%x_%j.err
#
# The project root is xf_pangenome_2026/ itself. Submit with:  sbatch jobs/run_xf_pangenome.sh
# Nothing below depends on the directory you submit from.

set -euo pipefail

# Environments live in scratch. Exported explicitly: `source ~/.bashrc` is unreliable in a
# non-interactive batch shell (most .bashrc files return early), and micromamba needs this prefix.
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX}
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate ${MAMBA_ROOT_PREFIX}/envs/xf_snake

# Slurm runs a COPY of this script from its spool dir, so $0 is useless there; use the submit dir
# when available, otherwise the script's own location.
if [[ -n "${SLURM_SUBMIT_DIR:-}" && -d "$SLURM_SUBMIT_DIR/workflow" ]]; then
  ROOT="$SLURM_SUBMIT_DIR"
else
  ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
fi
cd "$ROOT/workflow"

# --resources mem_mb keeps Snakemake from scheduling Roary (64 GB) + ClonalFrameML (32 GB) + Prokka
# jobs together past the 128 GB this allocation actually has.
#
# --rerun-triggers mtime: only re-run a step when its input files changed. Without it Snakemake also
# re-runs on "code changed" (any edit to a rule), which after a Snakefile fix would silently redo
# 103 Prokka jobs and Roary (~35 min). Provenance is still recorded; this only limits triggers.
snakemake --cores "${SLURM_CPUS_PER_TASK:-32}" \
  --resources mem_mb=120000 \
  --rerun-incomplete --rerun-triggers mtime --latency-wait 60
