# *Xylella fastidiosa* PanEffectome

![Status](https://img.shields.io/badge/status-manuscript_in_preparation-orange)
![Snakemake](https://img.shields.io/badge/Snakemake-%E2%89%A58.0-brightgreen)
![License: MIT](https://img.shields.io/badge/Code-MIT-blue)
![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey)

Computational pipeline for:

> **The *Xylella fastidiosa* PanEffectome reveals Xyps: putative effectors with predicted
> host-organelle targeting**
> Oseias R. Feitosa-Junior, et al. *Manuscript in preparation* (2026)

---

## Overview

*Xylella fastidiosa* is a xylem-limited plant pathogen with an unusually reduced genome and no
type III secretion system — so the effector repertoire that most vascular phytopathogens deploy
through T3SS has to be explained some other way. This repository contains the **in-silico pipeline**
used to define a pan-effectome across a curated set of **103 *X. fastidiosa* genomes** and to
prioritise candidate effectors carrying predicted plant-organelle targeting signals.

The pipeline takes genomes to candidates in six stages:

| # | Stage | Output |
|---|---|---|
| 1 | Pan-genome reconstruction, recombination-aware phylogeny | Core/accessory classification; masked core-genome tree |
| 2 | Secretome and transcriptome cross-referencing | Which candidates have independent expression/secretion support |
| 3 | Candidate annotation and structural confidence | Per-candidate information cards |
| 4 | Cross-species conservation | Is the candidate *Xylella*-specific or broadly conserved? |
| 5 | Structural-similarity network | Structural families among candidates (AlphaFold2 + Foldseek + Louvain) |
| 6 | Selection-pressure analysis | Tajima's D, dN/dS, McDonald–Kreitman |

Starting from ~4,300 predicted proteins, a secretion/topology/localisation funnel yields
**421 secreted candidates**, of which **49** carry a predicted nuclear localisation signal or
organelle transit peptide — the subset named *Xyps*.

> **Scope.** This repository covers the computational analyses only. Experimental validation of
> individual candidates is part of the same study but is not included here.

## Repository structure

```
xf-paneffectome/
├── workflow/
│   ├── Snakefile                       # Stage 1 as a reproducible DAG
│   ├── config.yaml                     # dataset, paths, tool parameters
│   └── profiles/ccast/config.yaml      # HPC submission profile
├── scripts/
│   ├── setup_ccast_envs.sh             # one-time tool environments on an HPC cluster
│   ├── ccast_env.sh, ccast_status.sh   # cluster environment helpers
│   ├── fig1_pangenome/                 # download → Prokka → Roary → ClonalFrameML → IQ-TREE
│   ├── fig2_secretome_transcriptome/   # literature cross-referencing + heatmaps
│   ├── fig3_xyp_infocard/              # per-candidate annotation cards
│   ├── fig4_conservation/              # cross-species BLASTP / Pfam / TM-align
│   ├── figS1_structural_clusters/      # TM-score network + community detection
│   ├── table_selection_pressure/       # Tajima's D, dN/dS, McDonald–Kreitman
│   ├── predictors/                     # secretion and localisation predictor submissions
│   ├── supp_tables/                    # supplementary table builders
│   └── fig5_phenotypes/                # extraction of phenotype figures from notebooks
├── jobs/                               # Slurm submission scripts, one per stage
├── data/
│   ├── primary_genome_accessions.txt   # the 103-genome curated set
│   ├── strain_subspecies_final.tsv     # curated subspecies assignment
│   └── README.md                       # data availability
├── docs/
│   ├── METHODS.md                      # step-by-step methods
│   └── SOFTWARE_VERSIONS.md            # tool and database versions that actually ran
├── environment_local.yml               # local analysis environment
├── environment_hpc.yml                 # cluster tool reference
└── environment_cloud.yml               # same tool set for a rented VM (standby)
```

## Methods summary

**Pan-genome.** Genomes annotated with Prokka using a Prodigal training file built from a complete
reference, which avoids the gene-call fragmentation seen with *ab initio* calls on repeat-rich
assemblies. Pan-genome built with Roary (`-i 80 -cd 100 -e -n -z -s -ap`).

**Recombination-aware phylogeny.** *X. fastidiosa* recombines extensively, so a naive core-genome
tree is misleading. Recombinant regions are inferred with ClonalFrameML on the multi-locus core
alignment and masked under two stringencies — full masking and a conservative regime keeping only
long, recurrent events — with a tree built for each so the effect of the choice is visible rather
than assumed. ClonalFrameML is used in preference to Gubbins because Gubbins expects a
reference-mapped whole-genome alignment, not Roary's concatenated per-gene alignment.

**Effector prediction funnel.** Classical and non-classical secretion (SignalP, SecretomeP),
transmembrane-domain exclusion (DeepTMHMM), subcellular localisation (PSORTb, WoLF PSORT),
and host-targeting signals (NLStradamus, SeqNLS, TargetP).

**Structural analysis.** AlphaFold2/ParaFold models, Foldseek searches against PDB100 and AFDB,
pairwise TM-scores, and Louvain community detection over the resulting similarity network. Two
separate Foldseek runs are involved, at different versions; see
[`docs/SOFTWARE_VERSIONS.md`](docs/SOFTWARE_VERSIONS.md).

See [`docs/METHODS.md`](docs/METHODS.md) for the step-by-step version and
[`docs/SOFTWARE_VERSIONS.md`](docs/SOFTWARE_VERSIONS.md) for the version of every tool and
database that actually produced the results — including the ones not yet recovered, which are
listed as such rather than guessed.

## Reproducibility design

Two deliberate choices, both of which exist because this pipeline is run more than once (the
curated set, then an expanded robustness set):

**The Stage 1 pipeline is a Snakemake DAG.** Every output declares the inputs and command that
produced it, re-runs are incremental (editing one genome re-runs one annotation job, not 103),
and an interrupted run resumes rather than restarting. `snakemake --dag | dot -Tsvg` renders the
dependency graph.

**Correctness checks are explicit, not implied.** A workflow manager guarantees that outputs came
from the declared inputs — it does not guarantee the answer is right, and will happily propagate a
bad result through a hundred reproducible re-runs. So the pipeline carries assertions that fail
loudly: the pan-genome stage verifies that the Roary matrix contains exactly the expected number of
genomes and that the core genome is of a plausible size (a near-empty core is the signature of a
contaminated assembly, not biology); the structural-network script verifies that it reproduces the
reference topology before emitting a figure.

One consequence worth recording: the TM-score matrix underlying the structural network is
**asymmetric**, because TM-score is length-normalised against one chain or the other. Edges are
therefore defined on the **reciprocal** score — both directions must clear TM ≥ 0.5. Using the
maximum instead collapses the network into a single artefactual hairball. This was determined by
sweeping both rules against the reference topology, not assumed.

## Setup

```bash
git clone https://github.com/oseias-r-junior/xf-paneffectome.git
cd xf-paneffectome

# Local analysis environment (plotting, statistics, table building)
conda env create -f environment_local.yml
conda activate xf-local
```

Stage 1 requires tools (Prokka, Roary, ClonalFrameML, IQ-TREE) distributed only for `linux-64`;
they will not install on ARM64 machines. On a cluster, install them with:

```bash
bash scripts/setup_ccast_envs.sh       # separate env per tool; Roary via container
```

The split into per-tool environments is not stylistic: a single environment containing all of them
does not solve in reasonable time, and Roary's conda recipe no longer resolves at all because its
Perl dependencies have moved past the pinned interpreter version. The script documents both
workarounds.

## Running

```bash
cd workflow
snakemake -n                            # dry run — inspect the plan first
snakemake --dag | dot -Tsvg > dag.svg   # dependency graph
snakemake --profile profiles/ccast      # submit to the cluster
```

Set `workdir` and the tool paths in `workflow/config.yaml` before the first run; they are
environment variables rather than hardcoded paths. Jobs write to the cluster's scratch filesystem
and the results are copied back on completion; nothing runs from a home or project directory.

## Data availability

Genome assemblies are public (NCBI, see [`data/`](data/README.md)). Analysis outputs and the
structural dataset will be released with the manuscript, as a Zenodo deposit linked from this
repository. See [`data/README.md`](data/README.md) for details.

## License

Code: [MIT](LICENSE-CODE) · Text and figures: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Contact

Oseias R. Feitosa-Junior — [@oseias-r-junior](https://github.com/oseias-r-junior)
