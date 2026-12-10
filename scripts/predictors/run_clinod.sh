#!/usr/bin/env bash
# NoD (clinod 1.3) on the 48 re-run sequences.
#
# NoD predicts NUCLEOLAR localization sequences (NoLS), not NLS. It is an extra layer,
# never a substitute for SeqNLS. Read the caveats at the bottom before using the numbers.
#
# Run in Ubuntu/WSL.
set -euo pipefail

PROJ="/mnt/c/Users/oseia/OneDrive/Documents/02_academic/publications/drafts/paper_pan_effectome"
FAA="$PROJ/xf-effectome-pangenome/supplementary_tables/predict_rerun_input.faa"
OUT="$PROJ/xf-effectome-pangenome/data/rerun_predictions/nod"
mkdir -p "$OUT"
cd "$OUT"

# ----------------------------------------------------------------- dependencies
# clinod shells out to `batchman`, the batch interpreter of SNNS 4.2. The SNNS home at
# www.ra.cs.uni-tuebingen.de no longer resolves, so SNNS is built here from the
# 4.2-patched source still published on SourceForge (verified downloadable, 2,188,658 bytes).
command -v java >/dev/null 2>&1 || {
    echo "Java is missing. Install it first:  sudo apt install default-jre"
    exit 1
}

if [ ! -x "$OUT/batchman" ]; then
    echo "building SNNS batchman..."
    # flex and bison are needed by batchman's parser
    command -v flex  >/dev/null || { echo "install flex:  sudo apt install flex";  exit 1; }
    command -v bison >/dev/null || { echo "install bison: sudo apt install bison"; exit 1; }

    [ -s snns-4.2-patched.tar.gz ] || \
        curl -fL -o snns-4.2-patched.tar.gz \
            'https://sourceforge.net/projects/snns/files/latest/download'
    # SourceForge serves an HTML landing page when the redirect is not followed, so check
    # that what arrived is really the 2.1 MB archive before unpacking it.
    tar -tzf snns-4.2-patched.tar.gz >/dev/null 2>&1 || {
        echo "the SNNS download is not a tar.gz ($(wc -c < snns-4.2-patched.tar.gz) bytes);"
        echo "delete it and retry, or fetch it by hand from sourceforge.net/projects/snns/files"
        exit 1; }
    rm -rf snns && tar xzf snns-4.2-patched.tar.gz

    cd snns
    # SNNS ships the autotools helper scripts of 1998, which predate ARM64: on this machine
    # they produce "Invalid configuration `aarch64-pc-linux-gnuoldld': machine `aarch64-pc'
    # not recognized" and configure stops. Replacing both with current ones is the standard
    # fix for building any pre-2000 autotools package, and it also drops the bogus "oldld"
    # suffix that the ancient config.guess derives from probing the linker.
    # (Taken from the gcc mirror; git.savannah.gnu.org serves the same files but is slow.)
    for f in config.sub config.guess; do
        curl -fL -o "configuration/$f" \
            "https://raw.githubusercontent.com/gcc-mirror/gcc/master/$f"
        chmod +x "configuration/$f"
        grep -q aarch64 "configuration/$f" || { echo "$f does not know aarch64"; exit 1; }
    done

    # 1990s C against a current GCC: these three classes of error are now fatal by default
    # (-fcommon for multiple tentative definitions; the rest were warnings until GCC 14).
    export CFLAGS="-O2 -fcommon -std=gnu89 -Wno-implicit-function-declaration \
-Wno-int-conversion -Wno-incompatible-pointer-types -Wno-return-mismatch"
    ./configure >configure.log 2>&1 || { tail -30 configure.log; exit 1; }

    # There is no top-level `batchman` target. The top-level Makefile offers only
    # makefiles / compile-kernel / compile-tools / compile-xgui, and batchman lives in
    # tools/sources, whose Makefile has `batchtools: $(BATCH_PRG)` with BATCH_PRG=batchman.
    # It links against ../../kernel/sources/libkernel.a and libfunc.a, so the kernel has to
    # be built first. compile-xgui is skipped on purpose: it needs Xlib/Motif and is the
    # part that will not build today. compile-tools is skipped too — it would build a dozen
    # other utilities we do not need, any of which could fail and stop the run.
    {
        make makefiles      && \
        make compile-kernel && \
        make -C tools/sources batchtools
    } >make.log 2>&1 || {
        echo "batchman build failed; last 40 lines of make.log:"
        tail -40 make.log
        echo
        echo "If this is 1990s C meeting ARM64 rather than a missing dependency, stop here"
        echo "and say so: the fallback is to skip SNNS entirely and run the network in"
        echo "Python. clinod-1.3.jar embeds the trained net"
        echo "(NOD/cli/TrainedOnAllData_165-9-1_Pat1000_4000cycles_run1.net), a plain"
        echo "165-9-1 feed-forward network whose forward pass is a few lines of numpy."
        exit 1; }
    cd "$OUT"
    found=$(find snns -name batchman -type f -perm -u+x 2>/dev/null | head -1)
    [ -n "$found" ] || { echo "batchman was not produced; see snns/make.log"; exit 1; }
    cp "$found" "$OUT/batchman"
fi
echo "batchman: $OUT/batchman"

[ -f clinod-1.3.jar ] || \
    curl -fL -o clinod-1.3.jar https://www.compbio.dundee.ac.uk/nod/downloads/clinod-1.3.jar

# ------------------------------------------------- the net header has to gain one line
# The network inside the jar was written in 2009 by a stock SNNS 4.2, whose header has nine
# sections. The 4.2-PATCHED kernel built above carries the "danysan" patch, which adds
# "init function" as title[20] in kernel/sources/kr_io.ph and raises the expected header
# section count to ten. So it rejects the file with "Loading file failed at line 15 :
# Incompatible file format" -- line 15 being "unit default section :", the first thing it
# reads after running out of header sections.
#
# Adding the line is the whole fix. It names the weight-INITIALIZATION function, which is never
# called here: clinod only does loadNet / loadPattern / setPattern / testNet / saveResult, so no
# weight is ever re-initialized and no prediction changes.
NET="NOD/cli/TrainedOnAllData_165-9-1_Pat1000_4000cycles_run1.net"
if ! unzip -p clinod-1.3.jar "$NET" | grep -q '^init function'; then
    echo "patching the net header inside clinod-1.3.jar..."
    command -v zip >/dev/null || { echo "install zip:  sudo apt install zip"; exit 1; }
    cp -n clinod-1.3.jar clinod-1.3.jar.orig
    rm -rf jarpatch && mkdir -p jarpatch && cd jarpatch
    unzip -q -o "$OUT/clinod-1.3.jar" "$NET"
    [ "$(grep -c '^update function' "$NET")" = 1 ] || { echo "anchor is not unique"; exit 1; }
    sed -i '/^update function/a init function     : Randomize_Weights' "$NET"
    zip -q "$OUT/clinod-1.3.jar" "$NET"
    cd "$OUT"
fi

# ----------------------------------------------------------------- run
# Valid formats are MINIMAL, MINIMAL_TAB, SHORT, MEDIUM, MEDIUM_TAB, FULL, COMPLETE -- there
# is no COMPLETE_TAB. MEDIUM_TAB is the one we want: one tab-delimited line per sequence with
# the sequence name (first word only), the number of NoLSs, their coordinates and the motifs.
java -jar clinod-1.3.jar \
    -in="$FAA" \
    -out="$OUT/nod_nols_48.tsv" \
    -bm="$OUT/batchman" \
    -f=MEDIUM_TAB

# FULL adds the per-window scores (window size 20, one score per line, assigned to the first
# residue), which is what tells us how close the negatives came to the 0.8 threshold.
java -jar clinod-1.3.jar \
    -in="$FAA" \
    -out="$OUT/nod_scores_48.txt" \
    -bm="$OUT/batchman" \
    -f=FULL

echo
wc -l nod_nols_48.tsv
head -5 nod_nols_48.tsv

# ----------------------------------------------------------------- caveats
cat <<'EOF'

CAVEATS, to be carried into any use of these numbers:
 1. NoD predicts nucleolar localization sequences (NoLS), a subset of basic motifs that
    send a protein to the nucleolus. It is NOT an NLS predictor and does not replace
    SeqNLS, NLStradamus or NucPred.
 2. The command-line version runs WITHOUT the Jpred secondary-structure input, which the
    Dundee documentation states is unavailable to clinod. The web server's own help calls
    that input the more accurate mode, so these scores are the reduced-input ones and are
    not interchangeable with web NoD results.
 3. The two documents disagree on the calling rule: the help page says a NoLS is a region
    where at least 8 consecutive 13-residue windows average >= 0.8, while the CLI help says
    windows scoring above 0.8 are predicted as NoLSs. Record which rule the output follows.
 4. NoD was trained on eukaryotic proteins. These are bacterial proteins, so a positive is
    a statement about sequence resemblance, not about a nucleolus Xylella does not have.
    Any use in the paper must be framed as host-cell targeting potential, with that said.
EOF
