#!/usr/bin/env bash
# Source this at the start of every CCAST session — do NOT execute it:
#
#     source ~/xf_pangenome_2026/scripts/ccast_env.sh
#
# (Executing it would set the variables in a subshell that dies immediately.)
#
# Consider adding that line to ~/.bashrc so every login is ready to go. If you do, keep it at the
# very top: many .bashrc files return early for non-interactive shells, which is exactly why the
# batch wrapper in jobs/ exports MAMBA_ROOT_PREFIX explicitly instead of relying on .bashrc.

export SCRATCH=/mmfs1/thunder/scratch/$USER
export PROJECT_DIR="$SCRATCH/xf_pangenome_2026"
export MAMBA_ROOT_PREFIX="$SCRATCH/micromamba"
export APPTAINER_CACHEDIR="$SCRATCH/apptainer_cache"
export PATH="$HOME/.local/bin:$PATH"

# micromamba needs its shell hook before `micromamba activate` works at all.
if command -v micromamba >/dev/null 2>&1; then
    eval "$(micromamba shell hook --shell bash)"
else
    echo "ccast_env.sh: micromamba not found on PATH (looked in \$HOME/.local/bin)" >&2
fi

# xfenv <short name> — activate one of the project environments.
#   xfenv snake    orchestration + python (snakemake, biopython, pandas, matplotlib)
#   xfenv prokka   prokka + prodigal
#   xfenv cfml     ClonalFrameML + IQ-TREE
# Roary is NOT a conda env — it runs from roary_3.13.0.sif via apptainer.
xfenv() {
    local short="${1:-}"
    case "$short" in
        snake|prokka|cfml) ;;
        *) echo "usage: xfenv {snake|prokka|cfml}"; return 2 ;;
    esac
    local name="xf_${short}"

    # Activate by name first. If the root prefix is reached through a different symlink than the
    # one micromamba recorded, name resolution can fail — fall back to the explicit env path.
    if ! micromamba activate "$name" 2>/dev/null; then
        micromamba activate "$MAMBA_ROOT_PREFIX/envs/$name" || {
            echo "xfenv: could not activate $name. Does it exist? Try: micromamba env list" >&2
            return 1
        }
    fi
    echo "active: $name"
}

# Quick jump to the project root.
xfcd() { cd "$PROJECT_DIR" || return 1; pwd; }

echo "project : $PROJECT_DIR"
echo "envs    : $MAMBA_ROOT_PREFIX/envs"
if [[ -d "$MAMBA_ROOT_PREFIX/envs" ]]; then
    # List what actually exists. There is NO xf_hpc environment — that name appears only as the
    # `name:` field of environment_hpc.yml, which is a reference list and is never built.
    printf '          '; ls "$MAMBA_ROOT_PREFIX/envs" 2>/dev/null | tr '\n' ' '; echo
else
    echo "          (none found — run: bash scripts/setup_ccast_envs.sh)"
fi
echo "commands: xfenv {snake|prokka|cfml} · xfcd · bash scripts/ccast_status.sh"
echo
echo "Reminder: nothing is active yet. Run 'xfenv snake' before snakemake."
