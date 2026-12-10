# Notes on 04a–07 (recombination masking scripts)

Files `04a_build_core_xmfa.py` through `07_iqtree_loop.sh` are **copies of your own scripts**
from `for_phylogenomic_analysis/scripts/`, originally written and run on CCAST for an unrelated
Xanthomonas translucens ("Xtt") collaboration — confirmed by you (2026-09): the `113` genome
count and the `/mmfs1/home/thunder.home/o.rodriguesfeitosa/...` paths belong to that project, not
to this Xylella paper. Only the pipeline *structure* is being reused here, not those parameters.

**Status as of 2026-09: fixed.** `04a_build_core_xmfa.py` and `04b_generate_core_xmfa.py` have
been updated in place:

1. **Hardcoded Xtt paths removed.** Both now use relative paths (`roary_out/pan_genome_sequences`,
   `roary_out/gene_presence_absence.csv`), so run them from the scratch working directory in
   `GUIDE.md` §0 (`/mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026`) and they'll find
   Roary's output where they expect it. The removed paths
   (`/mmfs1/home/thunder.home/o.rodriguesfeitosa/diel_paper_colab/...`) pointed at the *Xtt*
   project's directory — right cluster, wrong project. CCAST itself is back in use for this paper,
   with Tom Baldwin as collaborator/co-author.
2. **`expected_nseq` / `expected_sequences` corrected from 113 to 103.** 103 is the confirmed,
   definitive Xylella primary genome count (`data/primary_genome_accessions.txt` — 98 `GCF_*` +
   5 named strains). 113 was only ever the Xtt project's count and never applied to Xylella.
3. **CRITICAL — ClonalFrameML's `ML_sequence.fasta` contains ancestral sequences.** Confirmed on
   real data (2026-10): it holds the reconstructed sequence of every *internal tree node* next to
   the real genomes. For 103 genomes that is 103 + 102 = **205** records, with internal nodes named
   `NODE_104`, `NODE_105`, … Writing them straight into the masked alignment makes IQ-TREE treat
   ancestral reconstructions as extra taxa, which is what `maskrc-svg` normally prevents.
   `06b_mask_full.py` and `06c_mask_conservative.py` now take `--keep-ids` (the Snakefile passes
   `data/primary_genome_accessions.txt`) and abort if the IDs do not match; rule
   `check_masked_taxa` re-verifies the count before any tree is built.

   Note this affects ONLY the two scripts reading `ML_sequence.fasta`.
   `06d_gubbins_masking_optional.py` and `06e_data_driven_masking_alt.py` mask
   `core_gene_alignment.aln` (Roary's own concatenation, real taxa only) and were never exposed.
   Verified against the original Xanthomonas translucens project, which used that safe path:
   its `core_nonrecombinant.aln` has exactly 113 sequences and its tree 113 tips. No correction
   was needed there.

4. **The two `cfml_*` prefixes are NOT an inconsistency** (earlier note here said otherwise —
   it was wrong). They record two deliberate ClonalFrameML runs: `cfml_output.*` from a run on the
   concatenated core alignment, consumed by `06a`/`06e`; `cfml_xmfa.*` from a run on the XMFA,
   consumed by `06b`/`06c`. Each pair is internally consistent, and the two coordinate systems are
   NOT interchangeable — masking `core_gene_alignment.aln` with XMFA coordinates would silently
   remove the wrong sites. This pipeline standardises on a single prefix set in `config.yaml`
   because it uses only the XMFA route; if you ever reintroduce `06e`, give it its own run.

5. **Reconcile filename prefixes between scripts.** `06a_distribution_analyzer.py` and
   `06e_data_driven_masking_alt.py` read `cfml_output.importation_status.txt`, while
   `06b_mask_full.py` and `06c_mask_conservative.py` read `cfml_xmfa.ML_sequence.fasta` /
   `cfml_xmfa.importation_status.txt`. These look like outputs from two different ClonalFrameML
   invocations (different `-name`/prefix arguments). Pick ONE ClonalFrameML run + prefix and make
   sure every downstream script points at the same output files — don't mix outputs from two
   different runs.
4. **04a vs. 04b, 06b vs. 06c, 06d vs. 06e** are alternates, not sequential steps — read each
   pair's docstring/settings block and pick one (see `GUIDE.md` §1.5 for the recommended choice:
   `04a` + `06b`/`06c` both, compared, then `07`).
5. `06d_gubbins_masking_optional.py` exists because you apparently tested Gubbins at some point.
   If you want a Gubbins-vs-ClonalFrameML comparison for the paper (defensible, some reviewers
   like seeing it), keep it; otherwise it's safe to ignore given the ClonalFrameML-is-the-right-
   tool-for-Roary-output reasoning in `GUIDE.md` §1.5.
6. **06a–07 checked (2026-09): no fix needed.** Unlike 04a/04b, none of `06a_distribution_analyzer.py`,
   `06b_mask_full.py`, `06c_mask_conservative.py`, `06d_gubbins_masking_optional.py`,
   `06e_data_driven_masking_alt.py`, or `07_iqtree_loop.sh` hardcode an absolute path or a genome
   count — they only reference local filenames (`cfml_output.*`, `cfml_xmfa.*`,
   `core_gene_alignment.aln`, etc.), so they run as-is from whatever working directory you're in.
   The only thing to fix in this group is the filename-prefix mismatch in point 3 above.
