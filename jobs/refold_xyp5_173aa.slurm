#!/bin/bash
#SBATCH --job-name=xyp5_fold
#SBATCH --account=CHANGE_ME_SLURM_ACCOUNT
#SBATCH --partition=gpus
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Re-predict the Xyp5 structure on the DEPOSITED Temecula1 protein.
#
# Why. The model in the structural layer was built on the 107-aa protein the pipeline
# filtered, which begins at the internal Met67 of WP_027700741.1 and is missing the entire
# lipoprotein signal peptide. The deposited protein is 173 aa: the same open reading frame
# read from its TTG initiation codon (the project's own CDS for PD1055 is 522 nt, TTG...TGA,
# and translates to WP_027700741.1 character for character). Xyp5 is one of the two
# candidates with a deletion phenotype, so this is the one model where the difference reaches
# a conclusion in the paper.
#
# READ THIS BEFORE SUBMITTING -- the result is not drop-in comparable.
# The 421 models in the structural layer were produced by the collaboration with
# ParaFold/AlphaFold2, not with LocalColabFold. A ColabFold model answers the question "is
# the full-length protein well modelled, and what does it look like" quickly and on free
# compute, but its pLDDT and its TM-scores are NOT strictly comparable with the other 420.
# For anything that goes into Fig. 2, S9a or the prioritisation score, the re-prediction
# should be done with ParaFold/AlphaFold2 on the same settings as the rest of the set, which
# means a run by the collaborators who produced the other 420 models. Use this job to get the
# answer now; use ParaFold for the figure.
#
# Submit (from CCAST, after copying the project to scratch):
#     cd "$SCRATCH/xf_pangenome_2026"
#     COLABFOLD_BIN=/path/to/localcolabfold/colabfold-conda/bin \
#       sbatch jobs/refold_xyp5_173aa.slurm
#
# AlphaFold work belongs on Thunder Prime (A100), not on Thunder. If `--partition=gpus` is
# not the Prime GPU partition on the cluster you are logged in to, change it before
# submitting; `sinfo -o '%P %G %D'` lists the partitions and their GPUs.

set -euo pipefail

# ---------------------------------------------------------------- scratch policy
# CCAST requires workloads to run in a subdirectory of $SCRATCH: no reads or writes at
# runtime in $HOME or /mmfs1/projects. $SCRATCH has no backup, so the last step copies the
# result back to $PROJECTS.
ROOT="${SLURM_SUBMIT_DIR:-${SCRATCH:?SCRATCH is not set}/xf_pangenome_2026}"
case "$ROOT" in
    *scratch*) : ;;
    *) echo "REFUSING TO RUN: $ROOT is not under scratch." >&2; exit 1 ;;
esac
cd "$ROOT"
mkdir -p logs tmp results/xyp5_refold
export TMPDIR="$ROOT/tmp"

IN="data/xyp5_WP_027700741_173aa.fasta"
OUT="results/xyp5_refold"
[ -s "$IN" ] || { echo "MISSING: $ROOT/$IN" >&2; exit 1; }

# The sequence is checked here rather than trusted: a 107-aa or 160-aa FASTA in this slot
# would silently reproduce the very problem the job exists to fix.
LEN=$(grep -v '^>' "$IN" | tr -d '[:space:]' | wc -c)
if [ "$LEN" -ne 173 ]; then
    echo "REFUSING: $IN is $LEN aa, expected the 173-aa deposited protein." >&2
    exit 1
fi
echo "input  : $IN ($LEN aa)"

# ---------------------------------------------------------------- environment
: "${COLABFOLD_BIN:?set COLABFOLD_BIN to the bin folder of the LocalColabFold install}"
export PATH="$COLABFOLD_BIN:$PATH"
command -v colabfold_batch >/dev/null || {
    echo "colabfold_batch not found in $COLABFOLD_BIN" >&2; exit 1; }
export TF_FORCE_UNIFIED_MEMORY=1 XLA_PYTHON_CLIENT_MEM_FRACTION=4.0 \
       XLA_PYTHON_CLIENT_ALLOCATOR=platform

echo "host   : $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
colabfold_batch --version || true
echo

# ---------------------------------------------------------------- predict
# Monomer, five models, so the pLDDT spread is visible rather than a single number.
colabfold_batch "$IN" "$OUT" \
    --num-models 5 --num-recycle 3 --num-relax 0 \
    --msa-mode mmseqs2_uniref_env --random-seed 0

# ---------------------------------------------------------------- report
echo
echo "== per-model pLDDT (from the scores JSONs) =="
python3 - "$OUT" <<'PY'
import glob, json, os, statistics, sys
out = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(out, "*scores*.json"))):
    with open(f) as fh:
        d = json.load(fh)
    if "plddt" in d:
        rows.append((os.path.basename(f), statistics.mean(d["plddt"])))
for name, m in rows:
    print(f"  {m:6.2f}   {name}")
if rows:
    best = max(r[1] for r in rows)
    print(f"\n  best mean pLDDT: {best:.2f}")
    print("  the model in the structural layer, built on the 107-aa protein, was 83.07;")
    print("  that number is not a like-for-like comparison (different sequence AND, here,")
    print("  a different predictor). Report the new value only against a ParaFold re-run.")
else:
    print("  no scores JSON found -- check the ColabFold output above")
PY

# ---------------------------------------------------------------- keep it
# $SCRATCH has no backup.
DEST="${PROJECTS:-/mmfs1/thunder/projects/thomas.t.baldwin}/xf_pangenome/qc/xyp5_refold"
mkdir -p "$DEST"
rsync -a "$OUT"/ "$DEST"/
echo
echo "copied to $DEST"
