# Software and database versions

State as of 2026-12-10. Only versions that actually ran the analysis are listed. Where a
version could not be recovered from the run itself, the row says so rather than guessing.

## Confirmed

| Tool / database | Version | How it was established |
|---|---|---|
| Roary | 3.13.0 | container image `roary_3.13.0.sif`, run under Apptainer 1.4.4 |
| Apptainer | 1.4.4 | HPC module |
| IQ-TREE | 3.1.4 | conda environment `xf_cfml` |
| HMMER (`jackhmmer`, `hmmsearch`) | 3.4 | HPC environment |
| BLAST+ | 2.16.0 | HPC environment |
| MAFFT | 7.526 | HPC environment |
| ParaFold | v1 | reported by the collaborator who ran it |
| Foldseek — PDB100 search over the 421 models | v3 (`v3-915ef7d`) | reported by the collaborator who ran it |
| PDB100 database (for the search above) | release 220722 | reported by the collaborator who ran it |
| US-align | v20220227 | reported by the collaborator who ran it |
| Foldseek — structural layer of the conservation figure | v10 (`10.941cd33`) | conda environment `xf_foldseek` |
| AlphaFold DB (models in the comparison pool) | v6 | model files are named `AF-*-F1-model_v6.pdb` |
| ColabFold / AlphaFold2-Multimer (docking pilot) | 1.6.3 / Multimer v3 | run log |

Two separate Foldseek runs are involved and they are **not** the same version. The PDB100
template search over the 421 ab initio models was run by collaborators with Foldseek v3; the
structural layer of the cross-species conservation figure was run here with Foldseek v10. Any
single "Foldseek version" statement about this project is wrong.

## Not yet recovered

| Tool | What is missing | Where the answer lives |
|---|---|---|
| Prokka | The annotation predates the current environment; 1.14.6 and 1.15.6 are both plausible. | Prokka writes its version into `PROKKA_*.txt` and into the GFF header of its own output. |
| PAML / `codeml` | Version, model and settings of an earlier run. | `codeml` writes the version into the header of its `mlc`/`rst` files. |
| ClonalFrameML | The binary prints `v1.20`, which matches no numbered release upstream. | The package version from the conda environment, not the binary string. |
| ESMFold | Version of the `fair-esm` build that produced 141 pool models. | The environment that ran `scripts/fig4_conservation/10b_esmfold_pool.py`. |
| NetworkX | Version that rendered the published network figures. | To be pinned when the final figures are regenerated. |
| MSA databases behind ParaFold | The methods say "full databases" without naming a release. | To be requested from the collaborator who ran ParaFold. |
| Web predictors (SignalP 6.0, SecretomeP 2.0, DeepTMHMM, WoLF PSORT, NLStradamus, NucPred, TargetP 2.0, ExPASy Compute pI/Mw) | Access dates. | To be recorded per server from the rerun outputs. |

## Note on one log file

`results/fig4/esmfold_run.log` records an intermediate state of the ESMFold pool (135 models,
17 failures) and must not be read as the final count. The final composition of the 387-protein
pool is `results/fig4/pool_models.tsv`: 205 AlphaFold DB models, 141 ESMFold models, 41 without
a model (30 too long for ESMFold, 11 failures).
