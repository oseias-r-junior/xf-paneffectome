#!/bin/bash
# One-off setup for the structure layer: Foldseek environment + AlphaFold proteome database (several GB, in scratch).
# Run on the LOGIN node (needs internet; it only downloads, no heavy computation):  bash jobs/foldseek_setup.sh
set -euo pipefail
SCR=/mmfs1/thunder/scratch/o.rodriguesfeitosa
export MAMBA_ROOT_PREFIX=$SCR/micromamba
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
ENV=/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_foldseek
[ -x "$ENV/bin/foldseek" ] || micromamba create -y -p "$ENV" -c conda-forge -c bioconda foldseek
mkdir -p $SCR/foldseek_db/tmp
cd $SCR/foldseek_db
if [ ! -s afdb_proteome.dbtype ]; then
  "$ENV/bin/foldseek" databases Alphafold/Proteome afdb_proteome tmp --threads 4
fi
ls -lh $SCR/foldseek_db | head
echo "setup done"
