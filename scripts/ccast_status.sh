#!/usr/bin/env bash
# One-shot status of the pangenome pipeline on CCAST.
#
#     bash scripts/ccast_status.sh
#
# Safe to `source` as well — every directory change happens inside a subshell, so your own shell
# is never moved. (An earlier version did a bare `cd` and stranded the caller in the project dir.)
#
# Answers, in order: what Slurm did, why the last failures failed, what Snakemake is doing, and
# how far the actual output files got. The last one matters because the whole pipeline runs as ONE
# Slurm job — `squeue` only confirms the allocation is alive, not which rule is executing.

PROJECT_DIR="${PROJECT_DIR:-/mmfs1/thunder/scratch/$USER/xf_pangenome_2026}"
EXPECTED_GENOMES=103

hr() { printf '%s\n' "------------------------------------------------------------"; }

hr; echo "SLURM — your jobs right now"; hr
squeue -u "$USER" -o "%.10i %.16j %.9T %.10M %.11L %.6C %.9m %R" 2>/dev/null \
  || echo "squeue unavailable (are you on a login node?)"
echo "(M = elapsed, L = time left. Empty table = nothing queued or running.)"

hr; echo "SLURM — recent job history"; hr
sacct -u "$USER" --starttime now-7days \
  --format="JobID%14,JobName%16,State%14,Elapsed%11,MaxRSS%10,ReqMem%9,ExitCode%8" 2>/dev/null \
  | head -24 || echo "sacct unavailable"
echo
echo "Reading this table: a FAILED job with MaxRSS in the few-thousand-K range died before it"
echo "loaded anything (usually a failed env activation under 'set -e'). A FAILED job with MaxRSS"
echo "in the GB range and a long Elapsed got real work done and then hit something."

echo; echo "project: $PROJECT_DIR"
[[ -d "$PROJECT_DIR" ]] || { echo "NOT FOUND — set PROJECT_DIR or check the path."; exit 1; }

(
cd "$PROJECT_DIR" || exit 1

hr; echo "JOB LOGS — the end of the three most recent runs"; hr
if compgen -G "logs/*.err" > /dev/null 2>&1 || compgen -G "logs/*.out" > /dev/null 2>&1; then
    for f in $(ls -t logs/*.err logs/*.out 2>/dev/null | head -3); do
        echo "--- $f  ($(stat -c %y "$f" 2>/dev/null | cut -d. -f1), $(stat -c %s "$f" 2>/dev/null) bytes)"
        tail -15 "$f" | sed 's/^/    /'
        echo
    done
else
    echo "no job logs in $PROJECT_DIR/logs/"
    echo "If jobs have run, they wrote their logs somewhere else — check the #SBATCH --output"
    echo "path in jobs/run_xf_pangenome.sh against this directory."
fi

hr; echo "SNAKEMAKE — most recent workflow log"; hr
LATEST_LOG=$(ls -t .snakemake/log/*.log workflow/.snakemake/log/*.log 2>/dev/null | head -1)
if [[ -n "$LATEST_LOG" ]]; then
    echo "log: $LATEST_LOG"
    grep -E "^\[|steps \(|Finished job|Error in rule|^rule |Exiting" "$LATEST_LOG" 2>/dev/null | tail -15
else
    echo "No Snakemake log found under $PROJECT_DIR."
    echo "If Slurm jobs ran for many minutes, Snakemake executed with a different working"
    echo "directory — compare 'workdir:' in workflow/config.yaml with this path."
fi

hr; echo "SNAKEMAKE — is the working directory locked?"; hr
if compgen -G ".snakemake/locks/*" > /dev/null 2>&1 || compgen -G "workflow/.snakemake/locks/*" > /dev/null 2>&1; then
    echo "LOCKED. If nothing is running (see the first table), a previous run was killed before it"
    echo "could clean up. Release with:  cd $PROJECT_DIR/workflow && snakemake --unlock"
else
    echo "not locked"
fi

hr; echo "OUTPUTS — how far the pipeline actually got"; hr
count() { local n; n=$(ls -d $1 2>/dev/null | wc -l); printf '  %-42s %s\n' "$2" "$n"; }
count "genomes/primary/*.fna"     "genomes downloaded      (/$EXPECTED_GENOMES)"
count "annotation/prokka/*/*.gff" "Prokka annotations      (/$EXPECTED_GENOMES)"
[[ -s roary_out/gene_presence_absence.csv ]] && echo "  Roary matrix                               present" || echo "  Roary matrix                               -"
[[ -s roary_out/core_gene_alignment.aln ]]   && echo "  Roary core alignment                       present" || echo "  Roary core alignment                       -"
[[ -s qc/core_genome_check.txt ]] && { echo "  core-genome sanity check:"; sed 's/^/      /' qc/core_genome_check.txt; } || echo "  core-genome sanity check                   -"
[[ -s xmfa/core_genes_corrected.xmfa ]]      && echo "  core XMFA                                  present" || echo "  core XMFA                                  -"
[[ -s cfml/cfml.importation_status.txt ]]    && echo "  ClonalFrameML                              present" || echo "  ClonalFrameML                              -"
count "masked/*.aln"              "masked alignments       (/2)"
count "trees/*.treefile"          "final trees             (/2)"
)

hr; echo "NEXT"; hr
echo "  what Snakemake still intends to do:   cd $PROJECT_DIR/workflow && snakemake -n | tail -25"
echo "  full error from a specific job:       sacct -j <jobid> --format=JobID,State,ExitCode,DerivedExitCode%20"
echo "  resource efficiency:                  seff <jobid>"
