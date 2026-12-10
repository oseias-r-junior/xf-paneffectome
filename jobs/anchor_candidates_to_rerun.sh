#!/bin/bash
#SBATCH --job-name=xf_anchor
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --partition=compute
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Anchor the 421 candidates onto the CCAST Roary re-run, so the Methods can state how many of
# them the re-run recovers instead of only stating how the mapping was done.
#
# WHY THIS JOB EXISTS. scripts/fig1_pangenome/19_map_candidates_to_new_roary.py was written for
# exactly this and was never run; the draft's placeholder "[N of the 421 candidates were
# recovered ...]" was replaced by prose. Until this runs, the manuscript cannot claim that the
# two Roary runs agree.
#
# Submit from the project root in SCRATCH (all paths here are relative to it, and the log paths
# above resolve against the submit directory):
#     cd "$SCRATCH/xf_pangenome_2026" && sbatch jobs/anchor_candidates_to_rerun.sh
#
# Needs, in the project root: roary_out/ (pan_genome_reference.fa, clustered_proteins,
# gene_presence_absence.csv) from the re-run, and effector_candidates_main_tables/
# XNP_pipeline.xlsx, which has to be rsynced up from the laptop first.

set -euo pipefail

# ---------------------------------------------------------------- project root, in scratch
# CCAST policy: all workloads run in SCRATCH, never in $HOME or /mmfs1/projects. $SCRATCH is
# set by the login environment; the literal fallback is the path the GUIDE records, and the
# job fails loudly rather than running from the wrong place.
ROOT="${SLURM_SUBMIT_DIR:-${SCRATCH:-/mmfs1/thunder/scratch/$USER}/xf_pangenome_2026}"
case "$ROOT" in
    *scratch*) : ;;
    *) echo "REFUSING TO RUN: $ROOT is not under scratch." >&2; exit 1 ;;
esac
cd "$ROOT"
mkdir -p logs qc/fig1 tmp
export TMPDIR="$ROOT/tmp"

for f in roary_out/pan_genome_reference.fa roary_out/clustered_proteins \
         roary_out/gene_presence_absence.csv \
         effector_candidates_main_tables/XNP_pipeline.xlsx; do
    [ -s "$f" ] || { echo "MISSING INPUT: $ROOT/$f" >&2; exit 1; }
done

# ---------------------------------------------------------------- environment
# The job needs BLAST+ and a python with pandas and openpyxl, and no single project env has
# both: xf_snake carries the python side, xf_prokka the BLAST side. Rather than assume either
# env exists at the expected prefix -- the first run of this job printed an empty python line
# because it did not -- each half is resolved explicitly and verified, and a missing half is
# built once.
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${SCRATCH:-/mmfs1/thunder/scratch/$USER}/micromamba}"
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
echo "mamba root: $MAMBA_ROOT_PREFIX"
echo "envs      : $(ls "$MAMBA_ROOT_PREFIX/envs" 2>/dev/null | tr '\n' ' ')"

# -- BLAST+ --------------------------------------------------------------------
BLAST_ENV="$MAMBA_ROOT_PREFIX/envs/xf_blast"
if [ ! -x "$BLAST_ENV/bin/tblastn" ]; then
    echo "creating $BLAST_ENV (one-off)"
    micromamba create -y -p "$BLAST_ENV" -c conda-forge -c bioconda --channel-priority strict \
        "blast>=2.14"
fi
[ -x "$BLAST_ENV/bin/tblastn" ] || { echo "no tblastn in $BLAST_ENV" >&2; exit 1; }
export PATH="$BLAST_ENV/bin:$PATH"

# -- python with pandas and openpyxl -------------------------------------------
# PY is set to an interpreter, by absolute path, that has actually been tested for the two
# imports. No `micromamba activate` is involved, so an env that is missing or half-built shows
# up here as a skipped candidate instead of as an empty variable three lines later.
PY=""
for cand in "$MAMBA_ROOT_PREFIX/envs/xf_snake/bin/python3" \
            "$MAMBA_ROOT_PREFIX/envs/xf_anchor/bin/python3" \
            "$MAMBA_ROOT_PREFIX/envs/xf_prokka/bin/python3" \
            "$(command -v python3 || true)"; do
    [ -x "$cand" ] || continue
    if "$cand" -c 'import pandas, openpyxl' 2>/dev/null; then PY="$cand"; break; fi
    echo "  (skipping $cand: pandas or openpyxl missing)"
done
if [ -z "$PY" ]; then
    echo "building $MAMBA_ROOT_PREFIX/envs/xf_anchor (one-off)"
    micromamba create -y -p "$MAMBA_ROOT_PREFIX/envs/xf_anchor" \
        -c conda-forge --channel-priority strict python pandas openpyxl
    PY="$MAMBA_ROOT_PREFIX/envs/xf_anchor/bin/python3"
    "$PY" -c 'import pandas, openpyxl' || { echo "xf_anchor is still unusable" >&2; exit 1; }
fi

echo "root      : $ROOT"
echo "python    : $PY"
"$PY" -c 'import sys, pandas; print("           ", sys.version.split()[0], "pandas", pandas.__version__)'
echo "tblastn   : $(tblastn -version | head -1)"
echo

# ---------------------------------------------------------------- run
"$PY" scripts/fig1_pangenome/19_map_candidates_to_new_roary.py \
    --xlsx effector_candidates_main_tables/XNP_pipeline.xlsx \
    --roary-dir roary_out \
    --out qc/fig1 \
    --min-id 95.0 --min-cov 0.90 --n-genomes 103 \
    --threads "${SLURM_CPUS_PER_TASK:-8}"

# ---------------------------------------------------------------- the sentence, spelled out
# Printed into the job log so the number can be read straight off it.
"$PY" - <<'PY'
import pandas as pd
t = pd.read_csv("qc/fig1/candidates_in_new_roary.tsv", sep="\t")
rec = t[t["status"] == "recovered"]
n, tot = len(rec), len(t)
core = int((rec["category"] == "core").sum())
print()
print("=" * 78)
print("%d of the %d candidates are recovered in the re-run at >=95%% identity and" % (n, tot))
print(">=90%% query coverage (%.1f%%); %d of those sit in core clusters (%.1f%% of the"
      % (100 * n / tot, core, 100 * core / n if n else 0))
print("recovered set).")
print()
print("Not recovered: %s" % t["status"].value_counts().drop("recovered", errors="ignore").to_dict())
print("=" * 78)
PY

# ---------------------------------------------------------------- keep the result
# SCRATCH has no backup, so the one small output file is copied to the archival project
# directory. Everything else (the BLAST db, the FASTA) is reproducible and stays behind.
ARCHIVE="/mmfs1/thunder/projects/thomas.t.baldwin/xf_pangenome/qc/fig1"
mkdir -p "$ARCHIVE"
rsync -a qc/fig1/candidates_in_new_roary.tsv "$ARCHIVE/"
echo "archived -> $ARCHIVE/candidates_in_new_roary.tsv"
