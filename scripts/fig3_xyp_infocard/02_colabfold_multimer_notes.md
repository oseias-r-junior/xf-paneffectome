# Optional addition — ColabFold-Multimer host-target hypothesis

Rationale (see docs/METHODS.md §3): a blind effector-vs-whole-proteome interaction screen isn't feasible
in two weeks, but a hypothesis-driven pair is. Since Xyp2/Xyp5 carry NLS/TP motifs:

- NLS-bearing candidate -> pair against *Vitis vinifera* or *Arabidopsis thaliana* **importin-α**
  (nuclear import receptor)
- TP-bearing candidate -> pair against the relevant **TOM/TIC** (chloroplast) or **TOM**
  (mitochondria) import-complex receptor subunit

## Steps

1. Pull the plant sequence from UniProt (search "importin alpha Vitis vinifera" or
   "TOM20 Vitis vinifera", etc.) — grab the canonical isoform FASTA.
2. Open ColabFold's AlphaFold2-multimer notebook:
   https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb
3. Paste both sequences (Xyp + plant partner) separated by `:` in the multimer input field.
4. Run with default settings (free Colab GPU tier is enough for a 2-chain complex this size).
5. Report `ipTM` and `pTM` from the output as supporting (not confirmatory) in-silico evidence —
   be explicit in the text that this is a hypothesis test, not a validated interaction.

This is roughly one afternoon of hands-on Colab time (mostly waiting on the queue), not a new
wet-lab experiment.
