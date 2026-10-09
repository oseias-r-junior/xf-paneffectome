# Data availability

This repository versions **code and small curated lists only**. Genome assemblies, annotation
output, alignments and structural models are not committed — they are large, and some are
unpublished or belong to third parties.

## In this repository

| File | Description |
|---|---|
| `primary_genome_accessions.txt` | The curated 103-genome set: 98 RefSeq assembly accessions plus 5 strains deposited under strain names (CFBP8416, Dixon, Fb7, GB514, Griffin-1). This is the single source of truth for which genomes the analysis covers. |
| `primary_genome_roary_ids_raw.txt` | The same 103 genomes as the internal identifiers used by Roary (`<accession>_<gene number>`), kept so the mapping back to strain names is reproducible. |
| `../scripts/fig4_conservation/species_list.csv` | The 26 comparison species used for cross-species conservation, with the ecological niche assigned to each and a justification column. |

## Obtained from public sources

**Genome assemblies.** Downloaded from NCBI with the `datasets` CLI by
`scripts/fig1_pangenome/01_download_genomes.sh`, which also splits them into the curated primary
set and the remainder (used only as a robustness check). The curated set follows the selection
criteria of Uceda-Campos et al. (2022), *Microorganisms* — removal of laboratory mutants and
duplicates, minimum tRNA and rRNA gene complements, and contamination/ambiguity thresholds.

**Secretome and transcriptome datasets.** Cross-referencing uses supplementary tables from
previously published studies. These are *not* redistributed here — retrieve them from the
publishers. `scripts/fig2_secretome_transcriptome/` documents which table from which paper feeds
which comparison.

## Released with the manuscript

| Dataset | Notes |
|---|---|
| Prokka annotations and Roary pan-genome matrix | Regenerable from the accession list via `workflow/Snakefile`. |
| Masked core-genome alignments and phylogenies | Regenerable; will also be deposited. |
| AlphaFold2 models, Foldseek results, pairwise TM-score matrix | Produced by the structural-genomics collaboration; unpublished at present. Required by `scripts/figS1_structural_clusters/01_plot_network.py` — place in `data/figS1_structural_network/`. Available on reasonable request in the meantime. |
| Per-candidate prediction tables (SignalP, SecretomeP, TMHMM, PSORT, NLS/transit peptide) | Will be released as supplementary material. |

## Reproducing from scratch

Everything in Stage 1 derives from `primary_genome_accessions.txt` alone:

```bash
cd workflow
snakemake -n     # inspect the plan
snakemake --profile profiles/slurm
```

Stages 2–6 depend on the prediction tables above and on third-party supplementary data, so they
become fully reproducible on publication.
