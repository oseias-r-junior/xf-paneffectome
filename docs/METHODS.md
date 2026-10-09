# Methods

Step-by-step description of the computational pipeline. Each section states where the step runs
(**local** = a workstation; **cluster** = a Slurm HPC system) and which script implements it.

---

## 0. Compute environment

Prokka, Roary, ClonalFrameML, Gubbins and IQ-TREE are distributed through Bioconda almost
exclusively for `linux-64`. There is no `linux-aarch64` build of Roary at all, and Prokka's
Perl dependency chain does not resolve on that platform, so these five tools require an x86_64
machine. Everything else — plotting, statistics, network analysis, table building — is pure
Python/R and runs anywhere.

Two further constraints shape `scripts/setup_cluster_envs.sh`:

**One environment per tool.** A single environment containing all of the above does not solve in
reasonable time; separate environments solve in seconds to minutes and keep the Perl-era tools
away from the Python ones.

**Roary runs from a container.** Its Bioconda package is currently unsatisfiable: roary 3.12/3.13
pin perl 5.26, while their Perl dependencies (`perl-file-temp`, `perl-env-path`,
`perl-test-output`, `perl-capture-tiny`) now exist only for perl ≥ 5.32. The BioContainers image
is the binary Bioconda built while the recipe still resolved.

```bash
# Local
conda env create -f environment.yml && conda activate xf-local

# Cluster
bash scripts/setup_cluster_envs.sh
```

Run from a scratch filesystem rather than a home directory. Roary's per-gene alignments and BLAST
intermediates over ~100 genomes exceed typical home quotas, and the failure arrives hours into the
run. Scratch is usually purged on a rolling window, so copy each stage's outputs to durable
storage as it completes.

---

## 1. Pan-genome and recombination-aware phylogeny

Implemented end-to-end as a Snakemake DAG in `workflow/Snakefile`. The individual scripts in
`scripts/fig1_pangenome/` can also be run by hand in the order below.

### 1.1 Genome set

The study uses **103 curated genomes** (`data/primary_genome_accessions.txt`): 98 RefSeq
accessions plus five strains deposited under strain names. Curation follows Uceda-Campos et al.
(2022) — removal of laboratory mutants and duplicates, minimum tRNA and rRNA complements, and
contamination and ambiguous-base thresholds.

All remaining public assemblies form a separate **robustness set**, used only to confirm that the
candidate list is stable under a larger sample. It is reported as supplementary material and does
not replace the primary analysis.

The accession list is the single source of truth: the workflow asserts that its length matches
`expected_nseq` in `config.yaml` and refuses to start otherwise.

```bash
bash scripts/fig1_pangenome/01_download_genomes.sh genomes   # local
```

Roary identifies genomes by an internal `<accession>_<gene number>` convention;
`00_map_genome_ids_to_strains.py` resolves these back to strain names through the NCBI
`datasets` CLI.

### 1.2 Annotation

```bash
prodigal -i <reference>.fna -t temecula1.trn -p single
prokka --kingdom Bacteria --genus Xylella --species fastidiosa \
       --locustag "$STRAIN" --prefix "$STRAIN" --prodigaltf temecula1.trn \
       --proteins reference_proteins.faa --outdir prokka_out/"$STRAIN" "$FASTA"
```

The Prodigal training file addresses gene-call fragmentation on repeat-rich assemblies.
`--proteins` improves product naming but does not alter gene calls, so it does not itself repair
fragmented long genes; that requires pan-genome-level refinement such as Panaroo.

One job per genome — `scripts/fig1_pangenome/02_prokka_array.slurm` as a Slurm array, or
automatically as independent jobs under the Snakemake Slurm executor.

### 1.3 Pan-genome

```bash
roary -e --mafft -p 16 -i 80 -cd 100 -z -s -ap -f roary_out prokka_out/*/*.gff
```

The heaviest step: request a full node (16+ cores, 64+ GB RAM).

**Sanity check (`check_core_genome`).** The workflow verifies that the Roary matrix contains
exactly the expected number of strain columns and that the core genome is of a plausible size,
and fails the run otherwise. A near-empty core is the signature of a contaminated or misassembled
genome in the set rather than a biological result.

### 1.4 Recombination masking

*X. fastidiosa* recombines extensively, so an unmasked core-genome tree misrepresents the
phylogeny. Recombinant regions are inferred with ClonalFrameML on the multi-locus core alignment:

```bash
python 04a_build_core_xmfa.py --expected-nseq 103
ClonalFrameML starting_tree.nwk core_genes_corrected.xmfa cfml -xmfa_file true -emsim 100
python 06a_distribution_analyzer.py    # event-size distribution, before choosing a stringency
python 06b_mask_full.py                # mask every inferred recombinant site
python 06c_mask_conservative.py        # mask only long (≥1 kb), recurrent (≥2 events) regions
```

ClonalFrameML rather than Gubbins: Gubbins expects a reference-mapped whole-genome alignment,
whereas the input here is Roary's concatenated per-gene core alignment. `06d` provides an optional
Gubbins comparison for reviewers who want one.

Both masking regimes are carried forward and a tree is built for each, so the effect of the
stringency choice is reported rather than assumed.

### 1.5 Phylogeny

```bash
iqtree3 -s <masked>.aln -m GTR+G -bb 1000 -nt AUTO
```

Trees are rendered as circular cladograms with annotation rings for predicted candidate
localisation — nucleus, mitochondria, chloroplast, and a fourth ring for candidates without an
organelle assignment. `09_prepare_itol_datasets.py` writes iTOL annotation files;
`09b_circular_tree_ggtree.R` is a fully scripted alternative.

### 1.6 Prediction funnel

The secretion and targeting funnel reduces ~4,300 predicted proteins to 421 secreted candidates
and then to the 49 carrying a nuclear localisation signal or an organelle transit peptide:

all proteins → classical/non-classical secretion (SignalP, SecretomeP) → transmembrane-domain
exclusion (DeepTMHMM) → subcellular localisation (PSORTb, WoLF PSORT) → size exclusion →
host-targeting signals (NLStradamus, SeqNLS, TargetP).

`08_filtering_funnel_plot.py` renders the funnel from the per-stage counts.

**WoLF PSORT** is run from the standalone command-line distribution
([github.com/fmaguire/WoLFPSort](https://github.com/fmaguire/WoLFPSort)), not the web server, so
the step is scriptable and version-pinned. Use the `plant` model: the question is where a
bacterial effector would localise inside the plant host. Where the protein sits within the
bacterium is a different question, answered by PSORTb.

---

## 2. Secretome and transcriptome cross-referencing

Candidates are cross-referenced against published *X. fastidiosa* secretome and transcriptome
studies to identify which have independent experimental support. Locus tags from each source are
standardised to a common reference before comparison
(`03_map_candidates_to_references.py`), then rendered as presence/absence heatmaps
(`02_plot_heatmaps.py`).

Third-party supplementary tables are not redistributed here; `data/README.md` lists the sources.

---

## 3. Candidate annotation cards

`fig3_xyp_infocard/01_build_infocard.py` assembles per-candidate summaries: product annotation,
molecular weight and length, signal-peptide probability and cleavage site, non-classical secretion
score, pan-genome category and prevalence, AlphaFold2 pLDDT, and the best Foldseek hit against
PDB100 with its TM-score.

`02_colabfold_multimer_notes.md` documents an optional hypothesis-driven step: candidates carrying
a nuclear localisation signal are modelled against plant importin-α, and those carrying transit
peptides against organelle import-complex receptor subunits, using ColabFold in multimer mode.
Interface pTM/ipTM is reported as supporting, not confirmatory, evidence.

---

## 4. Cross-species conservation

Candidates are searched against 26 bacterial species spanning six ecological niches — plant
pathogens, plant symbionts, plant endophytes, soil bacteria, human pathogens and insect-associated
bacteria (`fig4_conservation/species_list.csv`, with a justification column per species and
explicit flags on the ambiguous assignments).

Three layers, thresholds as in the manuscript: BLASTP (E ≤ 1e-10, identity ≥ 50%, bidirectional
coverage ≥ 65%), Pfam domain architecture via HMMER, and structural similarity via TM-align
(TM ≥ 0.5).

---

## 5. Structural-similarity network

AlphaFold2 models (ParaFold) for all 421 candidates, Foldseek searches against PDB100 and AFDB,
all-against-all pairwise TM-scores, and Louvain community detection over the resulting network.

`figS1_structural_clusters/01_plot_network.py` rebuilds the network from the TM-score matrix and
verifies that it reproduces the reference topology before emitting a figure.

**Edge definition.** The TM-score matrix is asymmetric, because TM-score is length-normalised
against one chain or the other. Edges are therefore defined on the **reciprocal** score: both
directions must satisfy TM ≥ 0.5. This was established by sweeping both collapse rules (minimum
and maximum of the two directional scores) across thresholds and comparing the resulting topology
against the reference; the maximum rule merges the network into a single artefactual hairball,
while the minimum rule reproduces the reported community structure exactly.

---

## 6. Selection pressure

Per-gene nucleotide diversity and neutrality statistics for the candidate set against a panel of
reference virulence and housekeeping genes:

- **Tajima's D** — recomputed with `scikit-allel` (`01_fix_tajimas_d.py`).
- **dN/dS** — codon alignments and PAML `codeml`.
- **McDonald–Kreitman test** — `02_prepare_mkado_input.py` builds the input from per-gene
  intraspecific alignments plus an outgroup ortholog (*X. citri*); the test is run with MKado.

`03_build_table.py` assembles the final table, and also emits a forest-plot alternative.

---

## Workflow execution

```bash
cd workflow
snakemake -n                            # dry run — inspect the plan before committing
snakemake --dag | dot -Tsvg > dag.svg   # dependency graph
snakemake --profile profiles/slurm      # submit to the cluster
```

A dry run is worth the thirty seconds: it validates the genome count against the configuration,
resolves every path, and reports the full job list before anything is submitted.

A workflow manager guarantees that outputs derive from the declared inputs via the declared
commands. It does not guarantee the result is correct, and will reproduce a wrong answer exactly
as faithfully as a right one. The explicit assertions in §1.3 and §5 exist for that reason.
