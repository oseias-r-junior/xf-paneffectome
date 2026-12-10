#!/bin/bash
# Prints the versions of every tool used in the pipeline, for the Methods. Run on a CCAST login node (nothing heavy):
#     bash jobs/print_tool_versions.sh 2>&1 | tee tool_versions.txt
# then copy tool_versions.txt back with scp. Environment names are the ones in the project notes (xf_snake, xf_prokka, xf_cfml);
# edit the lists below if yours differ. A missing tool prints "not found" instead of stopping the script.
export MAMBA_ROOT_PREFIX=/mmfs1/thunder/scratch/o.rodriguesfeitosa/micromamba
ROOT=/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
eval "$(micromamba shell hook -s bash)" 2>/dev/null

try() { printf '%-22s' "$1"; shift; "$@" 2>&1 | head -n 2 | tr '\n' ' '; echo; }

echo "== xf_prokka"; micromamba activate xf_prokka
try prokka        prokka --version
try blast+        blastp -version
echo "== roary (Apptainer image)"
try roary         apptainer exec "$ROOT/roary_3.13.0.sif" roary --version
echo "== xf_cfml"; micromamba activate xf_cfml
try ClonalFrameML ClonalFrameML -version
echo "== xf_snake"; micromamba activate xf_snake
try snakemake     snakemake --version
try iqtree3       iqtree3 --version
try python        python3 --version
try packages      python3 -c "import numpy,pandas,scipy,matplotlib,networkx;print('numpy',numpy.__version__,'pandas',pandas.__version__,'scipy',scipy.__version__,'matplotlib',matplotlib.__version__,'networkx',networkx.__version__)"
try scikit-allel  python3 -c "import allel;print('scikit-allel',allel.__version__)"
try biopython     python3 -c "import Bio;print('biopython',Bio.__version__)"
try hmmer         jackhmmer -h
try hmmsearch     hmmsearch -h
try foldseek      foldseek version
try codeml        bash -c "codeml </dev/null | head -n 2"
try mafft         mafft --version
try seqkit        seqkit version
echo "== other tools used on the laptop/WSL (not on CCAST): US-align, ParaFold/AlphaFold2, iTOL (web), SignalP 6, DeepTMHMM, TargetP 2, WoLF PSORT (web servers: record the access date)"
