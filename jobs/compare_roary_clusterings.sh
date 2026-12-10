#!/bin/bash
#SBATCH --job-name=xf_cmpclust
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=compute
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Compare the two Roary clusterings DIRECTLY, by gene membership, rather than through a tblastn
# search against one family representative.
#
# READ THIS BEFORE SUBMITTING. The headline answer is already in hand without this job, from
# data that exists on the laptop: for the 393 candidates whose family is found in both runs, the
# isolate count is identical for 72.8% and within two for 84.2%, the pan-genome category agrees
# for 92.1%, and every family that was core in the first run is core in the re-run (54/54). All
# five named Xyps sit at 103/103 isolates in both. See results/fig1/ANCHORING_README.md.
#
# This job answers the wider question -- do the two runs partition ALL the genes the same way --
# and it needs the FIRST run's own output, which the project may no longer have: the re-run
# exists precisely because part of the original material became unavailable. The job therefore
# checks for that input first and stops with a clear message instead of half-answering.
#
# Before submitting, check whether the first run's output is on the cluster at all:
#     find "$SCRATCH" "$HOME" /mmfs1/thunder/projects/thomas.t.baldwin \
#          -maxdepth 6 -name clustered_proteins -printf '%s\t%p\n' 2>/dev/null
# If exactly one path turns up besides roary_out/, pass it:
#     cd "$SCRATCH/xf_pangenome_2026"
#     sbatch jobs/compare_roary_clusterings.sh /path/to/first_run_dir
#
# What it reports: how many of the first run's families survive as a family of the re-run with
# the same membership, how many are split, how many are merged, and the Adjusted Rand Index of
# the two partitions over the genes both runs annotate. Genes present in only one run are
# counted separately and excluded from the index, because re-annotation changes the gene set and
# an index computed over a changing universe is not interpretable.

set -euo pipefail

ROOT="${SLURM_SUBMIT_DIR:-${SCRATCH:-/mmfs1/thunder/scratch/$USER}/xf_pangenome_2026}"
case "$ROOT" in
    *scratch*) : ;;
    *) echo "REFUSING TO RUN: $ROOT is not under scratch." >&2; exit 1 ;;
esac
cd "$ROOT"
mkdir -p logs qc/fig1 tmp
export TMPDIR="$ROOT/tmp"

FIRST="${1:-}"
if [ -z "$FIRST" ]; then
    cat >&2 <<'MSG'
No first-run directory given.

This job cannot be done without the FIRST Roary run's own clustered_proteins. That file is what
records which genes the first run put in which family; nothing else substitutes for it, and the
anchoring already done (results/fig1/candidates_in_new_roary.tsv) is the best available answer
without it.

Run the find command in the header. If the file does not exist anywhere, the direct comparison
is not possible, and that is the finding: report the anchoring result instead and say that the
first run's clustering is not available for re-inspection.
MSG
    exit 2
fi
# Accept either the run directory or the clustered_proteins file itself: passing the file is the
# natural mistake, and silently appending the filename to it produced a confusing MISSING path
# the first time this ran.
case "$FIRST" in
    */clustered_proteins) FIRST_CP="$FIRST" ;;
    *) FIRST_CP="$FIRST/clustered_proteins" ;;
esac
[ -s "$FIRST_CP" ] || { echo "MISSING: $FIRST_CP" >&2; exit 1; }
[ -s roary_out/clustered_proteins ] || {
    echo "MISSING: $ROOT/roary_out/clustered_proteins" >&2; exit 1; }
# Comparing the re-run with itself is not a comparison; it would return ARI = 1.0 and mean
# nothing. Refuse it explicitly rather than report a perfect score.
if [ "$(readlink -f "$FIRST_CP")" = "$(readlink -f roary_out/clustered_proteins)" ]; then
    echo "REFUSING: that is the re-run's own clustered_proteins. Comparing a clustering with" >&2
    echo "itself yields ARI = 1.0 and says nothing. The first run's file is required." >&2
    exit 2
fi

# ---------------------------------------------------------------- environment
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${SCRATCH:-/mmfs1/thunder/scratch/$USER}/micromamba}"
export PATH="$HOME/.local/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
PY=""
for cand in "$MAMBA_ROOT_PREFIX/envs/xf_anchor/bin/python3" \
            "$MAMBA_ROOT_PREFIX/envs/xf_snake/bin/python3" \
            "$(command -v python3 || true)"; do
    [ -x "$cand" ] || continue
    if "$cand" -c 'import pandas' 2>/dev/null; then PY="$cand"; break; fi
    echo "  (skipping $cand: pandas missing)"
done
[ -n "$PY" ] || { echo "no python with pandas; run jobs/anchor_candidates_to_rerun.sh first, which builds xf_anchor" >&2; exit 1; }
echo "python : $PY"
echo "first  : $FIRST/clustered_proteins"
echo "re-run : $ROOT/roary_out/clustered_proteins"
echo

# ---------------------------------------------------------------- compare
FIRST="$FIRST" "$PY" - <<'PY'
import os
from collections import Counter, defaultdict

def read(path):
    """clustered_proteins: one line per family, 'name: id id id ...'."""
    gene2fam, fam2genes = {}, {}
    with open(path) as fh:
        for line in fh:
            name, _, ids = line.partition(":")
            genes = ids.split()
            fam2genes[name.strip()] = set(genes)
            for g in genes:
                gene2fam[g] = name.strip()
    return gene2fam, fam2genes

a2f, af = read(os.path.join(os.environ["FIRST"], "clustered_proteins"))
b2f, bf = read("roary_out/clustered_proteins")
print("first run : %d families, %d genes" % (len(af), len(a2f)))
print("re-run    : %d families, %d genes" % (len(bf), len(b2f)))

shared = set(a2f) & set(b2f)
print("genes in both: %d (first-only %d, re-run-only %d)"
      % (len(shared), len(set(a2f) - shared), len(set(b2f) - shared)))
if not shared:
    raise SystemExit("\nNo gene identifier is shared between the two runs. The re-annotation "
                     "renamed every locus tag, so membership cannot be compared directly and "
                     "the anchoring result is the only available answer.")

# family-level fate, restricted to the shared genes
identical = split = merged = 0
for fam, genes in af.items():
    g = genes & shared
    if not g:
        continue
    images = {b2f[x] for x in g}
    if len(images) > 1:
        split += 1
    elif (bf[images.pop()] & shared) == g:
        identical += 1
    else:
        merged += 1
tot = identical + split + merged
print("\nfirst-run families with at least one shared gene: %d" % tot)
print("  same membership in the re-run : %d (%.1f%%)" % (identical, 100*identical/tot))
print("  split across re-run families  : %d (%.1f%%)" % (split, 100*split/tot))
print("  merged into a larger family   : %d (%.1f%%)" % (merged, 100*merged/tot))

# Adjusted Rand Index over the shared genes, computed from the contingency table directly so
# that no scikit-learn dependency is needed.
from math import comb
cont = defaultdict(int)
ca, cb = Counter(), Counter()
for g in shared:
    cont[(a2f[g], b2f[g])] += 1
    ca[a2f[g]] += 1
    cb[b2f[g]] += 1
n = len(shared)
sij = sum(comb(v, 2) for v in cont.values())
si = sum(comb(v, 2) for v in ca.values())
sj = sum(comb(v, 2) for v in cb.values())
exp = si * sj / comb(n, 2)
mx = (si + sj) / 2
print("\nAdjusted Rand Index over the %d shared genes: %.4f" % (n, (sij - exp) / (mx - exp)))
print("(1.0 = the two runs partition the shared genes identically.)")
PY

echo
echo "note: nothing is written to disk by this job; the log IS the result."
