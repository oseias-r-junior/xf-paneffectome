#!/usr/bin/env bash
# Re-run, on the 48 changed sequences, the two predictors of the funnel that can be
# run without a web form. The other four are web-only: see WEB_SUBMISSIONS.md.
#
# Run this in Ubuntu/WSL, NOT on CCAST: these are small jobs and SignalP goes through
# the BioLib cloud, so there is nothing to schedule.
set -euo pipefail

PROJ="/mnt/c/Users/oseia/OneDrive/Documents/02_academic/publications/drafts/paper_pan_effectome"
FAA="$PROJ/xf-effectome-pangenome/supplementary_tables/predict_rerun_input.faa"
OUT="$PROJ/xf-effectome-pangenome/data/rerun_predictions"

test -s "$FAA"
mkdir -p "$OUT"/{signalp6,nlstradamus,targetp2,wolfpsort,secretomep2,nucpred}
printf 'input: %s  (%s sequences)\n' "$FAA" "$(grep -c '^>' "$FAA")"

# --------------------------------------------------------------------------- 1. SignalP 6.0
# Same route that worked for DeepTMHMM: the DTU app on BioLib, via the pybiolib client.
# App: DTU/SignalP-6, pinned to the version that is current today.
#   organism 'other'  = Gram-negative/other, which is what the Methods will declare
#   mode 'fast'       = the distilled model; use 'slow' only if you want the full one
# Print the app's own argument list first and sanity-check the flag names against it:
#   "$BIOLIB" run DTU/SignalP-6:0.0.56 --help
#
# Ubuntu 24.04's system Python is PEP 668 "externally managed", so `pip install` into it
# fails. Do NOT use --break-system-packages. Use whatever biolib is already on PATH (the
# one that ran DeepTMHMM in November), and otherwise build a venv of its own.
if command -v biolib >/dev/null 2>&1; then
    BIOLIB="$(command -v biolib)"
    echo "using the biolib already on PATH: $BIOLIB"
else
    VENV="$HOME/.venvs/biolib"
    if [ ! -x "$VENV/bin/biolib" ]; then
        echo "creating a virtualenv for pybiolib at $VENV"
        python3 -m venv "$VENV" || {
            echo "python3-venv is missing; install it with:  sudo apt install python3-venv"
            exit 1
        }
        "$VENV/bin/pip" install --quiet --upgrade pip pybiolib
    fi
    BIOLIB="$VENV/bin/biolib"
    echo "using $BIOLIB"
fi
"$BIOLIB" --version || true

# The app's own argument list, kept for the record (fetched once):
if [ ! -s "$OUT/signalp6/signalp6_help.txt" ]; then
    "$BIOLIB" run DTU/SignalP-6:0.0.56 --help > "$OUT/signalp6/signalp6_help.txt" 2>&1 || true
fi

# --output_dir is REQUIRED, and it must be the literal relative path `output`: the app runs a
# post-processing step inside its container (generate_output.py) that reads output/output.json.
# Giving it a host path, or omitting it, makes that step fail with FileNotFoundError even
# though the prediction itself completes. The biolib client then brings the finished job's
# files back into ./biolib_results of whatever directory you ran it from.
cd "$OUT/signalp6"
if [ -s biolib_results/prediction_results.txt ]; then
    echo "SignalP 6.0 already done ($(grep -vc '^#' biolib_results/prediction_results.txt) rows); skipping."
else
    "$BIOLIB" run DTU/SignalP-6:0.0.56 \
        --fastafile "$FAA" \
        --output_dir output \
        --organism other \
        --mode fast
    find biolib_results -maxdepth 1 -type f ! -name '*_plot.*' 2>/dev/null \
        || echo "no biolib_results/ -- see signalp6_help.txt"
fi
cd - >/dev/null

# --------------------------------------------------------------------------- 2. NLStradamus
# Standalone tarball from the Moses lab. Flags of v1.8, as the binary itself prints them:
#   -i input   -t posterior threshold   -m 1 two-state   -a 1 posterior   -tab tabular
# These match the web form's "2 state HMM" + "Posterior" + cutoff 0.6.
cd "$OUT/nlstradamus"
# .patched marks a binary built from the corrected source; the unpatched build left by an
# earlier run must be discarded, so the marker and not the binary is what gates this block.
if [ ! -f .patched ]; then
    rm -f NLStradamus NLStradamus.cpp
    curl -fL -o NLStradamus.1.8.tar.gz \
        http://www.moseslab.csb.utoronto.ca/NLStradamus/NLStradamus/NLStradamus.1.8.tar.gz
    tar xzf NLStradamus.1.8.tar.gz

    # The 1.8 C++ source has a real defect that makes it segfault on every sequence when
    # built with a modern compiler. Two member functions of class Sequence are declared
    # `bool` and contain NO return statement at all:
    #
    #     bool appendLine(string seq_line){ m_sequence += seq_line; }
    #     bool setHeader(string header){    m_seq_ID = header;      }
    #
    # Falling off the end of a non-void function is undefined behaviour. GCC of 2012 left
    # a usable value in the return register by accident; current GCC treats that path as
    # unreachable and the generated code runs into garbage. Both functions are called for
    # every header and every sequence line, which is why all 48 sequences crashed.
    #
    # Both call sites discard the result, so returning true changes nothing but the crash.
    python3 - <<'PY'
src = open("NLStradamus.cpp", encoding="utf-8", errors="replace").read()
for anchor in ("m_sequence += seq_line;", "m_seq_ID = header;"):
    assert src.count(anchor) == 1, "anchor not unique: " + anchor
    src = src.replace(anchor, anchor + "\n\t\treturn true;")
open("NLStradamus.cpp", "w", encoding="utf-8").write(src)
print("patched the two bool functions that had no return statement")
PY
    # -Wall so that any further instance of the same class of defect is visible
    g++ -O3 -Wall -o NLStradamus NLStradamus.cpp
    touch .patched
    rm -f seq_s*.faa tmp_s*.tsv id_map.tsv nlstradamus_failures.txt
fi

# Settings equivalent to the web form: 2-state HMM, posterior, threshold 0.6.
if ./NLStradamus -i "$FAA" -t 0.6 -m 1 -a 1 -tab > nlstradamus_posterior_0.6.tsv 2>nlstradamus_stderr.txt; then
    echo "NLStradamus: $(grep -vc '^$' nlstradamus_posterior_0.6.tsv) output lines"
    head -3 nlstradamus_posterior_0.6.tsv
else
    echo "NLStradamus still failing (exit $?); stderr:"
    cat nlstradamus_stderr.txt
fi

echo
echo "Done with the two scriptable ones. Four still need the web forms:"
echo "  TargetP 2.0, WoLF PSORT, SecretomeP 2.0, NucPred  ->  WEB_SUBMISSIONS.md"
