#!/usr/bin/env bash
# Download every current Xylella fastidiosa assembly from NCBI, then split into
# primary (curated set matching the original manuscript) vs. extra (robustness set).
#
# Requires: `ncbi-datasets-cli` (conda-forge, safe on the laptop/ARM64)
# Run on: laptop (lightweight — just downloads + unzips)
set -euo pipefail

OUTDIR="${1:-xf_all_genomes}"
mkdir -p "$OUTDIR"
cd "$OUTDIR"

echo "== Listing all current assemblies for taxon 2371 (Xylella fastidiosa) =="
datasets summary genome taxon 2371 --as-json-lines | jq -r '.accession' > all_xf_accessions.txt
N=$(wc -l < all_xf_accessions.txt)
echo "Found $N assemblies (was 572 on 2026-08-01 — sanity check this number looks similar or larger)"

echo "== Downloading genome FASTA for all assemblies =="
datasets download genome accession --inputfile all_xf_accessions.txt \
  --include genome --filename xf_all_genomes.zip
unzip -q -o xf_all_genomes.zip -d unpacked

# Datasets nests files as ncbi_dataset/data/<ACCESSION>/<ACCESSION>_*_genomic.fna
mkdir -p flat
find unpacked/ncbi_dataset/data -name "*.fna" -exec bash -c \
  'acc=$(basename $(dirname "$1")); cp "$1" "flat/${acc}.fna"' _ {} \;
echo "Flattened $(ls flat | wc -l) genome FASTA files into $OUTDIR/flat/"

# --- Split into primary vs. extra ---
# REQUIRES data/primary_genome_accessions.txt (one accession per line) — see data/README.md.
# Until you've confirmed/reconstructed that list, this step is skipped with a warning.
#
# The list path is resolved from THIS SCRIPT's location, not from the working directory. (The old
# relative "../data/..." pointed at <workdir>/../data after `cd "$OUTDIR"`, which does not exist when
# the repo sits in a subfolder of the workdir — that was the "not found" warning.)
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PRIMARY_LIST="${PRIMARY_LIST:-$REPO/data/primary_genome_accessions.txt}"
# Strain-name entries (CFBP8416, Dixon, Fb7, GB514, Griffin-1) are not NCBI accessions. Put their
# genome FASTA at data/manual_genomes/<name>.fna and they are copied into primary/ as well.
MANUAL_DIR="${MANUAL_DIR:-$REPO/data/manual_genomes}"

mkdir -p primary extra
if [[ -f "$PRIMARY_LIST" ]]; then
  missing=0
  while read -r acc; do
    [[ -z "$acc" ]] && continue
    # The list stores BARE accessions (GCF_000007245); NCBI files are versioned (GCF_000007245.1).
    src=$(ls flat/"${acc}".*.fna flat/"${acc}".fna 2>/dev/null | head -n1 || true)
    [[ -z "$src" && -f "$MANUAL_DIR/${acc}.fna" ]] && src="$MANUAL_DIR/${acc}.fna"
    if [[ -n "$src" ]]; then
      cp "$src" "primary/${acc}.fna"
    else
      echo "MISSING: no FASTA for '${acc}'" >&2; missing=$((missing + 1))
    fi
  done < "$PRIMARY_LIST"
  # extra = everything downloaded that is not in the primary list (compare version-stripped IDs)
  sed 's/\.[0-9]*$//' all_xf_accessions.txt | sort > .all_bare.txt
  sort "$PRIMARY_LIST" > .primary_sorted.txt
  comm -13 .primary_sorted.txt .all_bare.txt | while read -r acc; do
    src=$(ls flat/"${acc}".*.fna 2>/dev/null | head -n1 || true)
    [[ -n "$src" ]] && cp "$src" "extra/${acc}.fna"
  done
  echo "Primary set: $(ls primary | wc -l) genomes | Extra/robustness set: $(ls extra | wc -l) genomes"
  if (( missing > 0 )); then
    echo "ERROR: $missing primary genomes have no FASTA (see MISSING lines above)." >&2
    exit 1
  fi
else
  echo "ERROR: $PRIMARY_LIST not found." >&2
  exit 1
fi
