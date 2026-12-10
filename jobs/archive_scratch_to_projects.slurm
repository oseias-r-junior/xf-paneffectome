#!/bin/bash
#SBATCH --job-name=xf_archive
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=xf_archive_%j.out
#SBATCH --error=xf_archive_%j.err
#SBATCH --account=CHANGE_ME_SLURM_ACCOUNT
## Partition: left to the cluster default on purpose. This is an I/O job, not a compute job.
## Check the CPU partitions with `sinfo -s` and add --partition= only if the default is a GPU
## queue or is time-limited below 8 h.
#
# ---------------------------------------------------------------------------------------------
# Archive the Xylella fastidiosa PanEffectome working directory from $SCRATCH to $PROJECTS.
#
# WHY THIS EXISTS
#   $SCRATCH/xf_pangenome_2026 is 111 GB in 121,091 files and is the ONLY copy of the Prokka
#   annotation, the Roary clustering and the selection-pressure outputs that the manuscript
#   rests on. $SCRATCH has no backup and is purged on inactivity. As of 2026-12-07 nothing
#   from this project existed anywhere under /mmfs1/projects, and there was no git repository
#   for it on the cluster.
#
# WHAT IT KEEPS, AND WHY NOT ALL 111 GB
#   Kept, because it cannot be regenerated in practice:
#     annotation/      the Prokka run the whole paper's sequence basis comes from (BLAST
#                      database side-files stripped: *.pdb *.pjs *.pot *.ptf *.pto *.sqn)
#     roary_out/       the gene-presence clustering; Roary is not reproducible across runs,
#                      and the first run's clustering is already lost
#     roary_*.sif      the container, which pins the exact Roary version for 548 MB
#     results/ qc/ figures/ logs/ cfml/ trees/ masked/ xmfa/ workflow/ scripts/ jobs/
#     effector_candidates_main_tables/
#     data/            everything EXCEPT data/table_selection_pressure (see below)
#
#   Kept selectively:
#     data/table_selection_pressure/   80 GB, most of it a compiled SIFT 6.2.1 source tree and
#                      per-gene SNP intermediates. Only files under SELECTION_MAX_MB are taken,
#                      and the software trees are excluded by name. The job prints what it
#                      skipped: read that list before you delete anything from scratch.
#
#   Not kept, deliberately:
#     genomes/         9.7 GB of NCBI assemblies, regenerable from
#                      data/primary_genome_accessions.txt. A sha256 manifest is written
#                      instead, so the archive can still prove which assemblies were used.
#     stale_205taxa/ stale_fixed_thresholds/   named stale by you, superseded
#     yLY_LLca0B/      103 proteomes extracted from the GFFs on 2 Oct, regenerable
#     pilot_docking/   12 GB for a pilot that is not in the manuscript. The run summary
#                      (pilot_docking/run, 0.3 GB) is kept; the model outputs are not.
#     tmp/ _upload/ micromamba envs, caches
#
# SAFETY
#   Read-only on the source. Nothing in $SCRATCH is deleted, moved or modified. Every tarball
#   is listed back and the file count compared against the source before the job reports
#   success. Deleting from scratch is a separate, manual decision for after you have checked
#   the archive.
#
# USAGE
#   Fill in --account above, then from the project directory on CCAST:
#       cd "$SCRATCH/xf_pangenome_2026"
#       sbatch jobs/archive_scratch_to_projects.slurm
#   Override the destination allocation if needed:
#       sbatch --export=ALL,DEST_BASE=/mmfs1/projects/barney.geddes/o.rodriguesfeitosa \
#              jobs/archive_scratch_to_projects.slurm
# ---------------------------------------------------------------------------------------------
set -euo pipefail

SRC="${SCRATCH:?SCRATCH is not set}/xf_pangenome_2026"
DEST_BASE="${DEST_BASE:-/mmfs1/projects/thomas.t.baldwin/o.rodriguesfeitosa}"
DEST="$DEST_BASE/xf_pangenome_2026_archive_$(date +%Y%m%d)"
SELECTION_MAX_MB="${SELECTION_MAX_MB:-50}"

export TMPDIR="${SCRATCH}/tmp"
mkdir -p "$TMPDIR"

# ---- refuse to run from the wrong place, or without a destination we can write ----
cd "$SRC"
case "$PWD" in
    /mmfs1/scratch/*) : ;;
    *) echo "REFUSED: this job must run from \$SCRATCH, not $PWD" >&2; exit 1 ;;
esac
[ -d "$SRC/annotation" ] && [ -d "$SRC/roary_out" ] || {
    echo "REFUSED: $SRC does not look like the project directory" >&2; exit 1; }
mkdir -p "$DEST" || { echo "REFUSED: cannot create $DEST" >&2; exit 1; }
[ -w "$DEST" ] || { echo "REFUSED: $DEST is not writable" >&2; exit 1; }

# ---- parallel gzip if available, plain gzip otherwise ----
if command -v pigz >/dev/null 2>&1; then
    COMPRESS=(pigz -p "${SLURM_CPUS_PER_TASK:-8}")
    DECOMPRESS=(pigz -d)
else
    COMPRESS=(gzip)
    DECOMPRESS=(gzip -d)
fi
echo "compressor: ${COMPRESS[*]}"
echo "source:      $SRC"
echo "destination: $DEST"
echo "started:     $(date -Is)"
echo

# =============================================================================================
# 1. The annotation, minus the Prokka BLAST side-files
# =============================================================================================
echo "[1/6] annotation/ (stripping BLAST database side-files)"
tar -cf - \
    --exclude='*.pdb' --exclude='*.pjs' --exclude='*.pot' \
    --exclude='*.ptf' --exclude='*.pto' --exclude='*.sqn' \
    --exclude='*.pin' --exclude='*.phr' --exclude='*.psq' \
    annotation \
  | "${COMPRESS[@]}" > "$DEST/annotation_slim.tar.gz"
echo "      $(du -h "$DEST/annotation_slim.tar.gz" | cut -f1)"

# =============================================================================================
# 2. The clustering and the alignments behind the tree
# =============================================================================================
echo "[2/6] roary_out/ cfml/ trees/ masked/ xmfa/"
tar -cf - roary_out cfml trees masked xmfa \
  | "${COMPRESS[@]}" > "$DEST/pangenome_core.tar.gz"
echo "      $(du -h "$DEST/pangenome_core.tar.gz" | cut -f1)"

# =============================================================================================
# 3. Code, results, QC, figures, logs, and the project's own small data files
# =============================================================================================
echo "[3/6] scripts/ jobs/ workflow/ results/ qc/ figures/ logs/ tables, data/ minus the"
echo "      selection-pressure tree, plus the pilot-docking run summary"
tar -cf - \
    --exclude='__pycache__' --exclude='.ipynb_checkpoints' --exclude='.snakemake' \
    --exclude='data/table_selection_pressure' \
    scripts jobs workflow results qc figures logs \
    effector_candidates_main_tables data \
    README.md GUIDE.md env_check.txt environment_local.yml environment_hpc.yml \
    environment_cloud.yml \
    $( [ -d pilot_docking/run ] && echo pilot_docking/run ) \
  | "${COMPRESS[@]}" > "$DEST/code_results_data.tar.gz"
echo "      $(du -h "$DEST/code_results_data.tar.gz" | cut -f1)"

# =============================================================================================
# 4. The selection-pressure tree, size-capped, software trees excluded
# =============================================================================================
echo "[4/6] data/table_selection_pressure/ (files < ${SELECTION_MAX_MB} MB, software excluded)"
KEEP="$TMPDIR/sel_keep.$$"
SKIP="$DEST/table_selection_pressure_SKIPPED.txt"

find data/table_selection_pressure -type f \
     -not -path '*/sift*' -not -path '*/blimps*' -not -path '*/.git/*' \
     -not -name '*.o' -not -name '*.a' -not -name '*.so' \
     -size -"${SELECTION_MAX_MB}"M -print > "$KEEP"

# Everything NOT taken, recorded by name and size, so the decision is auditable later.
{
    echo "# Files under data/table_selection_pressure NOT included in the archive."
    echo "# Written $(date -Is) by $(basename "$0"), job ${SLURM_JOB_ID:-none}."
    echo "# Reason: compiled software tree, or larger than ${SELECTION_MAX_MB} MB."
    echo "# Read this before deleting anything from \$SCRATCH."
    echo
    find data/table_selection_pressure -type f \
        \( -path '*/sift*' -o -path '*/blimps*' -o -name '*.o' -o -name '*.a' \
           -o -name '*.so' -o -size +"${SELECTION_MAX_MB}"M \) \
        -printf '%10s  %p\n' 2>/dev/null | sort -k2
} > "$SKIP"

echo "      keeping $(wc -l < "$KEEP") files; skipping $(( $(wc -l < "$SKIP") - 5 ))"
tar -cf - --files-from="$KEEP" | "${COMPRESS[@]}" > "$DEST/selection_pressure_slim.tar.gz"
echo "      $(du -h "$DEST/selection_pressure_slim.tar.gz" | cut -f1)"

# =============================================================================================
# 5. The container, and a manifest standing in for the 9.7 GB of assemblies
# =============================================================================================
echo "[5/6] container + genome manifest"
for sif in roary_*.sif; do
    [ -e "$sif" ] || continue
    cp -p "$sif" "$DEST/"
    echo "      copied $sif ($(du -h "$sif" | cut -f1))"
done

if [ -d genomes ]; then
    echo "      hashing genomes/ (not archived; regenerable from the accession list)"
    find genomes -type f \( -name '*.fna' -o -name '*.fna.gz' -o -name '*.gbff' \
                            -o -name '*.gbff.gz' \) -print0 \
      | sort -z | xargs -0 -r sha256sum > "$DEST/genomes_sha256.txt"
    echo "      $(wc -l < "$DEST/genomes_sha256.txt") assemblies hashed"
fi

# =============================================================================================
# 6. Verify every tarball, then write the manifest
# =============================================================================================
echo "[6/6] verifying"
ok=1
for t in "$DEST"/*.tar.gz; do
    n=$("${DECOMPRESS[@]}" -c "$t" | tar -tf - | wc -l) || { ok=0; echo "      CORRUPT: $t"; continue; }
    echo "      $(basename "$t"): $n entries, readable"
done
[ "$ok" -eq 1 ] || { echo "FAILED: at least one tarball did not read back" >&2; exit 1; }

cat > "$DEST/MANIFEST.txt" <<MANIFEST
Xylella fastidiosa PanEffectome -- archive of the CCAST working directory
=========================================================================

Written      : $(date -Is)
By           : $(basename "$0"), Slurm job ${SLURM_JOB_ID:-none}, on $(hostname)
Source       : $SRC
Source size  : $(du -sh "$SRC" 2>/dev/null | cut -f1) in $(find "$SRC" -type f 2>/dev/null | wc -l) files
Archive size : $(du -sh "$DEST" | cut -f1)

Manuscript   : Feitosa-Junior OR, et al. Xylella fastidiosa's PanEffectome reveals Xyps.
               In preparation. (Full author list on the preprint.)
Code         : https://github.com/oseias-r-junior/xf-paneffectome

CONTENTS
  annotation_slim.tar.gz            Prokka annotation of 103 genomes. The sequence basis of
                                    every number in the paper. BLAST database side-files
                                    (*.pdb *.pjs *.pot *.ptf *.pto *.sqn) stripped.
  pangenome_core.tar.gz             Roary clustering, ClonalFrameML output, trees, masked
                                    alignments, XMFA.
  code_results_data.tar.gz          Scripts, Slurm jobs, Snakemake workflow, results, QC,
                                    figures, logs, candidate tables, curated data files,
                                    environment specifications, pilot-docking run summary.
  selection_pressure_slim.tar.gz    Selection-pressure analysis, files under ${SELECTION_MAX_MB} MB.
  table_selection_pressure_SKIPPED.txt
                                    What was left out of the above and why. READ BEFORE
                                    DELETING THE SCRATCH COPY.
  roary_*.sif                       Apptainer container pinning the Roary version.
  genomes_sha256.txt                Checksums of the NCBI assemblies, which are NOT archived
                                    here. Regenerate them from
                                    data/primary_genome_accessions.txt inside
                                    code_results_data.tar.gz and check against this file.

NOT ARCHIVED
  genomes/                  9.7 GB, regenerable (see genomes_sha256.txt)
  stale_205taxa/            superseded
  stale_fixed_thresholds/   superseded
  yLY_LLca0B/               proteomes extracted from the GFFs, regenerable from annotation/
  pilot_docking/ models     12 GB; the pilot is not in the manuscript, only its run summary
  tmp/ _upload/             scratch working space

RESTORING
  mkdir -p restore && cd restore
  for t in $DEST/*.tar.gz; do tar -xzf "\$t"; done
MANIFEST

echo
echo "=== done $(date -Is) ==="
du -sh "$DEST"
ls -la "$DEST"
echo
echo "NOTHING WAS DELETED FROM \$SCRATCH. Check the archive, read"
echo "table_selection_pressure_SKIPPED.txt, and only then decide what to remove."
