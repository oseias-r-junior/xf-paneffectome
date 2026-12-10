#!/usr/bin/env bash
# One-time setup of the CCAST tool environments. Run on a login node or in an `srun --pty` session.
#
# WHY SEVERAL SMALL ENVIRONMENTS INSTEAD OF ONE
# A single environment holding prokka + roary + clonalframeml + gubbins + iqtree + snakemake did not
# solve within a 2 h job (job 22686 hit the time limit during "Resolving Environment"). One
# environment per tool solves in seconds to minutes and keeps Perl-era tools away from Python ones.
#
# WHY ROARY IS A CONTAINER
# `micromamba create -c conda-forge -c bioconda roary` is currently UNSATISFIABLE: roary 3.12/3.13
# pin perl 5.26, but their Perl dependencies (perl-file-temp, perl-env-path, perl-test-output,
# perl-capture-tiny) only exist for perl >= 5.32. The BioContainers image is the binary Bioconda
# built when the recipe still resolved. Verified on CCAST: `roary --version` -> 3.13.0.
#
# The `Failed to parse field 'noarch' (msgpack ...)` warnings printed by micromamba are harmless.
set -euo pipefail

SCRATCH=/mmfs1/thunder/scratch/o.rodriguesfeitosa
export MAMBA_ROOT_PREFIX="$SCRATCH/micromamba"       # envs live in scratch, not the small $HOME quota
export APPTAINER_CACHEDIR="$SCRATCH/apptainer_cache"
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"

CH=(-c conda-forge -c bioconda --channel-priority strict)

micromamba create -y -n xf_prokka "${CH[@]}" prokka prodigal
micromamba create -y -n xf_cfml   "${CH[@]}" clonalframeml "iqtree>=2.2"
# Orchestration + the Python used by the downstream scripts (04a, 06a-c, 08, 09):
micromamba create -y -n xf_snake  "${CH[@]}" "snakemake>=8" snakemake-executor-plugin-slurm \
  graphviz python biopython pandas openpyxl matplotlib
# Optional (only for 06d_gubbins_masking_optional.py):
# micromamba create -y -n xf_gubbins "${CH[@]}" gubbins

# Roary: container. Check `module avail apptainer` for the exact module name first.
module load apptainer/1.4.4
# Pull straight into scratch. Pulling to a path under a symlinked scratch dir failed once with
# "lstat ...: no such file" at the final SIF step; if that happens, pull to the current directory.
cd "$SCRATCH/xf_pangenome_2026"
[ -s roary_3.13.0.sif ] || apptainer pull roary_3.13.0.sif \
  docker://quay.io/biocontainers/roary:3.13.0--pl526h516909a_0

echo "--- verification ---"
micromamba run -n xf_prokka prokka --version
micromamba run -n xf_cfml ClonalFrameML -h | head -1
micromamba run -n xf_cfml iqtree2 --version | head -1
micromamba run -n xf_snake snakemake --version
apptainer exec roary_3.13.0.sif roary --version
