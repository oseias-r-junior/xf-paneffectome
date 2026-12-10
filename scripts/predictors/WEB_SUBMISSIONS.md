# The four web-only predictors, on the 48 changed sequences

Input for all four: `xf-effectome-pangenome/supplementary_tables/predict_rerun_input.faa`
(48 sequences, 58 to 458 aa, 8,920 residues in total). Every submission limit below is
comfortably satisfied, so there is **no need to split the file**.

Save each output under `xf-effectome-pangenome/data/rerun_predictions/<tool>/` and then run
`collect_rerun_predictions.py`, which merges whatever is present and fills in
`ACCESS_DATES.txt`.

The settings are not free choices: they are the ones the original 2023 round used, as
established from the output columns of `XNP_pipeline.xlsx` and recorded in `ACCESS_DATES.txt`.
Changing a model would make the 48 re-run values incomparable with the 373 that are not being
re-run.

---

## 1. TargetP 2.0 — **plant** model

<https://services.healthtech.dtu.dk/services/TargetP-2.0/>

- Upload the FASTA file.
- **Organism group: Plant.** This is not optional: the original round reported a chloroplast
  transit peptide (cTP) for Xyp5, and only the plant model outputs cTP.
- Output format: long output, and also tick the summary/tabular file if offered.
- Save as `targetp2/targetp2_plant_output.txt` (keep the `.gff3` too if offered).

There is no BioLib app and no API for TargetP 2.0 — I checked the BioLib catalogue, and the
only hits for "TargetP" are unrelated apps from other accounts.

## 2. WoLF PSORT — **plant** organism type

<https://wolfpsort.hgc.jp/>

- Organism type: **Plant** (the form offers Animal / Plant / Fungi). The original round used
  the plant model: its `PsortP` column holds Chloroplast / Nucleus / Cytoplasma, which are
  plant-model classes.
- Input: "From File", then the FASTA.
- Save the results page as `wolfpsort/wolfpsort_plant.html` **and** copy the plain-text
  prediction block into `wolfpsort/wolfpsort_plant.txt`.

The page documents no download, batch mode or API. There is a third-party `WoLFPSORT` app on
BioLib from a private account — I would not use it: the Methods have to name the server that
produced the numbers, and mixing a reimplementation into a table whose other rows came from
the official server is exactly the kind of thing a reviewer catches.

## 3. SecretomeP 2.0 — **Gram-negative bacteria**

<https://services.healthtech.dtu.dk/services/SecretomeP-2.0/>

- Organism: **Gram-negative bacteria**.
- Limits on this server: 100 sequences and 200,000 aa per submission; sequences of 40 to
  4,000 aa. Our shortest is 58 aa, so all 48 go in one submission.
- Save the result table as `secretomep2/secretomep2_gramneg.txt`. Columns are
  `# Name  NN-score  Odds  Weighted by prior  Warning`; the SecP score above 0.5 is the call.

Two things to know before you run it. DTU now labels SecretomeP 2.0 as outdated and kept
online for reference only, pointing users to DeepLoc-2.1 / DeepLocPro-1.0 instead; and the
only downloadable package on that page is version **1.0h**, not 2.0. Keep using 2.0 anyway,
for comparability with the original round, and let the Methods say that the server is
deprecated and give the access date. Do not substitute DeepLoc — that would be a different
predictor in the middle of a table.

## 4. NucPred — defaults

<https://nucpred.bioinfo.se/nucpred/>

- Use the **batch mode** (accepts up to 1,000 FASTA sequences); defaults, no parameters.
- Save as `nucpred/nucpred_scores.txt`. The score is the fraction of the 100 internal
  predictors voting "nuclear".

The home page advertises Perl source for the predictors, but the link it gives
(`https://nucpred.bioinfo.se/source`) returns 404, so there is no standalone to fall back on.

---

## What to record for each one

`collect_rerun_predictions.py` writes these into `ACCESS_DATES.txt`, but note them as you go:
the **access date** (the day you submit) and the **exact parameter** you selected. Those two
facts are what the Methods sentence and the supplementary table need; everything else is in
the output files.

## Two columns of the original workbook — settled on 2026-11-30

Neither affects the six submissions above; both are recorded here so the decision is not
re-opened later.

- **PSORTb: declared and kept, not re-run.** The Methods already say, under criterion (iii),
  that PSORTb predictions were recorded for visual comparison with the WoLF PSORT calls and did
  not contribute to the selection, citing Yu et al. 2010. Because it never fed the funnel there
  is nothing to re-run for the 48.
- **SeqNLS: kept and declared, not re-run.** It was dropped and then reinstated the same day,
  once the S2 numbers were checked. Of the 27 candidates with NLS = 1, NLStradamus accounts for
  24 and NucPred for 4 with 2 in both, which is 26. The twenty-seventh is **Xyp2 (PD0044)**,
  which has no hit from either: its NLS comes from SeqNLS alone. Xyp2 is one of the two mutants
  obtained and the bait of the docking pilot, and the Methods describe it as carrying an NLS and
  a signal peptide, so removing the predictor would have removed that claim without saying so.
  Its sequence did not change, so the call cannot be re-tested. The Methods now declare the
  predictor, the dead server, the union rule by which NLS calls were combined, and the fact that
  Xyp2 is the single call resting on SeqNLS. The in-text citation needs re-inserting in Word at
  the marker `[ADD ZOTERO CITATION: Lin and Hu 2013]`.
