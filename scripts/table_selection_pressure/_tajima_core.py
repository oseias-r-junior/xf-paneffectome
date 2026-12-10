#!/usr/bin/env python3
"""Shared, cross-checked core for the Tajima's D analyses.

WHY THIS MODULE EXISTS
----------------------
The original Tajima's D values were wrong because the formula had been transcribed without its
denominator. Transcribing the formula a second time, into a second script, is precisely how that
class of bug reproduces. So the formula lives here once, and every script that needs it imports
from here. `01_fix_tajimas_d.py` runs the independent scikit-allel cross-check against this
implementation, which means a mistake introduced here fails loudly in that script rather than
spreading silently into the per-clade and genome-wide analyses.

The textbook form (Tajima 1989), with every term explicit:

    a1 = sum_{i=1}^{n-1} 1/i                b1 = (n+1) / (3(n-1))
    a2 = sum_{i=1}^{n-1} 1/i^2              b2 = 2(n^2+n+3) / (9n(n-1))
    c1 = b1 - 1/a1                          c2 = b2 - (n+2)/(a1 n) + a2/a1^2
    e1 = c1/a1                              e2 = c2/(a1^2 + a2)
    theta_W = S / a1        theta_pi = mean pairwise differences
    D = (theta_pi - theta_W) / sqrt(e1 S + e2 S (S-1))      <- the denominator that was missing
"""
import math
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
from Bio import AlignIO

VALID = set("ACGT")

# The five named candidates. Kept here so the label mapping is identical across every script.
XYPS = {"PD0540": "Xyp1", "PD0044": "Xyp2", "PD1905": "Xyp3",
        "PD1168": "Xyp4", "PD1055": "Xyp5"}

# Minimum sample size at which Tajima's D is defined at all. The per-clade analysis runs close to
# this, so it is named rather than buried in a comparison.
MIN_N = 4


# --------------------------------------------------------------------------------------------
# alignment loading and cleaning
# --------------------------------------------------------------------------------------------
def load_alignment(path):
    """Return an (n_seq x n_site) array of upper-case bases, plus the sequence ids."""
    aln = AlignIO.read(str(path), "fasta")
    return np.array([list(str(r.seq).upper()) for r in aln]), [r.id for r in aln]


def trim_and_filter(mat, ids, max_col_gap, max_gap_frac):
    """Trim gap-dominated columns FIRST, then drop sequences still too gappy.

    The order matters, and getting it wrong produced two opposite failures on the real data:

      * Filtering sequences first, then requiring fully ungapped columns, dropped 102 of 103
        Xyp5 sequences. Diagnosis: a single sequence in that alignment is far longer than the
        rest, so the aligner opened 240 all-gap columns to fit it (564 - 324 = 240, and exactly
        102 of 103 sequences showed a gap fraction of 240/564 = 0.426). Those sequences are not
        fragmentary; the alignment is padded.
      * Not filtering at all made one fragmentary sequence in rpoB (70% gaps) contaminate nearly
        every column, reporting S = 0 for a 4,188 bp gene across 104 genomes.

    Trimming columns first removes the padding, after which the genuinely fragmentary sequences
    are the only ones left above the per-sequence threshold.
    """
    col_gap = np.array([(1 - np.isin(mat[:, j], list(VALID)).mean())
                        for j in range(mat.shape[1])])
    col_keep = col_gap <= max_col_gap
    trimmed = mat[:, col_keep]
    cols_dropped = int((~col_keep).sum())

    if trimmed.shape[1] == 0:
        return trimmed, [], len(ids), cols_dropped

    seq_gap = np.array([(1 - np.isin(row, list(VALID)).mean()) for row in trimmed])
    seq_keep = seq_gap <= max_gap_frac
    return (trimmed[seq_keep], [i for i, k in zip(ids, seq_keep) if k],
            int((~seq_keep).sum()), cols_dropped)


def segregating(mat):
    """Polymorphic columns, using only columns unambiguous across all retained sequences.

    Sites are dropped rather than imputed: Tajima's D depends on sample size, so letting n vary
    silently from site to site would bias it. Column retention is reported so that a gene whose
    alignment is too gappy to analyse is visible rather than appearing as "no variation".
    """
    keep, counts, clean_cols = [], [], 0
    for j in range(mat.shape[1]):
        col = mat[:, j]
        if not set(col) <= VALID:          # gap or ambiguity anywhere -> drop the site
            continue
        clean_cols += 1
        alleles, cnt = np.unique(col, return_counts=True)
        if len(alleles) > 1:
            keep.append(j)
            counts.append(cnt)
    return keep, counts, clean_cols


# --------------------------------------------------------------------------------------------
# the statistic, two ways
# --------------------------------------------------------------------------------------------
def segregating_fast(mat):
    """Vectorised equivalent of `segregating`, for scanning thousands of genes.

    `segregating` loops over columns in Python, which is fine for 18 genes and far too slow for a
    genome-wide scan of a few thousand. This returns the identical result; the equality is
    asserted in `selftest_segregating` and exercised by 05's --selftest, because a "fast path"
    that quietly disagrees with the validated path is exactly the kind of shortcut that put the
    wrong numbers in the table in the first place.
    """
    if mat.size == 0:
        return [], [], 0
    # Map bases to small ints; anything not in ACGT becomes -1 and invalidates its column.
    codes = np.full(mat.shape, -1, dtype=np.int8)
    for k, b in enumerate("ACGT"):
        codes[mat == b] = k

    clean = (codes >= 0).all(axis=0)           # columns unambiguous in every retained sequence
    if not clean.any():
        return [], [], 0
    sub = codes[:, clean]
    # Per-column counts of each of the four bases.
    counts4 = np.stack([(sub == k).sum(axis=0) for k in range(4)], axis=1)   # (n_clean, 4)
    n_alleles = (counts4 > 0).sum(axis=1)
    var_local = np.flatnonzero(n_alleles > 1)

    clean_idx = np.flatnonzero(clean)
    keep = clean_idx[var_local].tolist()
    counts = [counts4[i][counts4[i] > 0] for i in var_local]
    return keep, counts, int(clean.sum())


def selftest_segregating(trials=40, seed=0):
    """Assert that segregating_fast matches segregating on random alignments, gaps included."""
    rng = np.random.default_rng(seed)
    alphabet = np.array(list("ACGT-N"))
    for _ in range(trials):
        n, L = int(rng.integers(4, 30)), int(rng.integers(5, 120))
        mat = rng.choice(alphabet, size=(n, L), p=[.24, .24, .24, .24, .02, .02])
        k1, c1, cc1 = segregating(mat)
        k2, c2, cc2 = segregating_fast(mat)
        assert k1 == k2, "segregating_fast disagrees on which sites are variable"
        assert cc1 == cc2, "segregating_fast disagrees on the analysable column count"
        assert len(c1) == len(c2)
        for x, y in zip(c1, c2):
            assert sorted(map(int, x)) == sorted(map(int, y)), \
                "segregating_fast disagrees on allele counts"
    return trials


def tajima_textbook(n, counts):
    """D from the formula in this module's docstring. Returns (D, theta_pi, theta_W, S)."""
    S = len(counts)
    if S == 0 or n < MIN_N:
        return np.nan, 0.0, 0.0, S
    a1 = sum(1.0 / i for i in range(1, n))
    a2 = sum(1.0 / (i * i) for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)

    theta_w = S / a1
    # Mean pairwise differences: sum over sites of (1 - sum p_i^2) * n/(n-1)
    pairs = n * (n - 1) / 2
    theta_pi = sum((pairs - sum(c * (c - 1) / 2 for c in cnt)) / pairs for cnt in counts)

    var = e1 * S + e2 * S * (S - 1)
    return ((theta_pi - theta_w) / math.sqrt(var) if var > 0 else np.nan,
            theta_pi, theta_w, S)


def tajima_allel(counts):
    """The same quantity via scikit-allel, as an independent check."""
    try:
        import allel
    except ImportError:
        return np.nan, "scikit-allel not installed"
    if not counts:
        return np.nan, "no segregating sites"
    # Allele-count array: one row per variant site, columns = counts per allele.
    width = max(len(c) for c in counts)
    ac = np.zeros((len(counts), width), dtype=int)
    for i, c in enumerate(counts):
        ac[i, :len(c)] = sorted(c, reverse=True)
    try:
        return float(allel.tajima_d(allel.AlleleCountsArray(ac))), None
    except Exception as e:                       # API has moved between versions before
        return np.nan, f"{type(e).__name__}: {e}"


def tajima_from_alignment(mat0, ids0, max_col_gap=0.20, max_gap_frac=0.10):
    """Clean an alignment and return D plus the bookkeeping, as one call.

    Convenience wrapper so the per-clade and genome-wide scripts cannot accidentally clean the
    alignment differently from `01_fix_tajimas_d.py`.
    """
    mat, ids, dropped, cols_trimmed = trim_and_filter(mat0, ids0, max_col_gap, max_gap_frac)
    n, L = mat.shape
    keep, counts, clean_cols = segregating(mat)
    D, pi, tw, S = tajima_textbook(n, counts)
    return dict(n=n, length=L, sequences_dropped_gappy=dropped, columns_trimmed=cols_trimmed,
                columns_analysable=clean_cols, segregating_sites=S, theta_pi=pi,
                theta_watterson=tw, tajimas_D=D, _counts=counts, _ids=ids)


# --------------------------------------------------------------------------------------------
# mapping alignment sequence ids to genomes
# --------------------------------------------------------------------------------------------
_TRAILING_NUM = re.compile(r"^(?P<base>.+?)_\d+$")
# Roary names its outputs after the cluster and keeps the fasta suffix, so the same gene appears
# as `recA` in one file and `recA.fa` in another. Stripping is done in one place because the
# mismatch silently produced an empty dN/dS join on the first real run.
_ALN_SUFFIX = re.compile(r"\.(fa\.aln|fa|aln|fasta|fna|phy|nuc)$", re.IGNORECASE)


def norm_gene(name):
    """Strip alignment/fasta suffixes from a gene or cluster name."""
    prev = None
    out = str(name).strip()
    while out != prev:                 # `x.fa.aln` needs two passes
        prev = out
        out = _ALN_SUFFIX.sub("", out)
    return out


def resolve_ids(seq_ids, accessions, strain_to_accession=None):
    """Map alignment sequence ids onto genome accessions, trying several conventions.

    This is deliberately defensive. The per-gene alignments come from the earlier `snp_analysis`
    archive rather than from this pipeline's Roary run, so their header convention is not
    guaranteed to be the one used in `data/strain_subspecies.tsv`. Guessing wrong here would not
    crash — it would silently assign sequences to the wrong subspecies and produce per-clade D
    values that look entirely plausible and are meaningless. So every strategy reports its match
    rate and the caller decides.

    Note on stripping: Roary locus tags look like `GCF_000006725_01044`, and the accession itself
    contains underscores. Only the LAST `_<digits>` group is removed.

    Returns (mapping seq_id -> accession, diagnostics dict).
    """
    accessions = set(accessions)
    strain_to_accession = strain_to_accession or {}

    def strip_tag(x):
        m = _TRAILING_NUM.match(x)
        return m.group("base") if m else None

    strategies = {
        "exact accession": lambda x: x if x in accessions else None,
        "locus tag (strip trailing _digits)": lambda x: (
            strip_tag(x) if strip_tag(x) in accessions else None),
        "strain name": lambda x: strain_to_accession.get(x),
        "strain name on stripped tag": lambda x: strain_to_accession.get(strip_tag(x) or ""),
        "accession as substring": lambda x: next(
            (a for a in accessions if a in x), None),
    }

    best, best_name, rates = {}, None, {}
    for name, fn in strategies.items():
        hit = {s: fn(s) for s in seq_ids}
        hit = {k: v for k, v in hit.items() if v}
        rates[name] = len(hit) / len(seq_ids) if seq_ids else 0.0
        if len(hit) > len(best):
            best, best_name = hit, name

    unmatched = [s for s in seq_ids if s not in best]
    return best, dict(strategy=best_name, rates=rates,
                      matched=len(best), total=len(seq_ids),
                      unmatched_examples=unmatched[:5],
                      examples=list(seq_ids)[:5])


def load_subspecies(path):
    """Read the subspecies assignment, with an explanation rather than a traceback if absent."""
    import pandas as pd
    p = Path(path)
    if not p.exists():
        sys.exit(
            f"Not found: {p}\n\n"
            "This file assigns each genome to subsp. fastidiosa, multiplex or pauca, and the\n"
            "per-clade analyses cannot start without it. It is produced by\n"
            "  scripts/fig1_pangenome/09c_assign_subspecies.py\n"
            "from the masked core tree, so either copy it across from the machine where Figure 1\n"
            "was built, or regenerate it here:\n\n"
            "  python scripts/fig1_pangenome/09c_assign_subspecies.py \\\n"
            "      --tree trees/core_conservative_masked.treefile \\\n"
            "      --counts figures/fig1_panelB_counts.tsv\n\n"
            "Expected: 19 fastidiosa, 29 multiplex, 23 pauca, 32 unassigned.")
    df = pd.read_csv(p, sep="\t")
    missing = {"accession", "strain", "subspecies"} - set(df.columns)
    if missing:
        sys.exit(f"{p} is missing column(s): {', '.join(sorted(missing))}")
    return df


def report_resolution(diag, min_rate=0.90):
    """Print the mapping diagnosis. Returns True if it is good enough to trust."""
    print(f"  id convention detected: {diag['strategy']!r} "
          f"({diag['matched']}/{diag['total']} sequences mapped)")
    print(f"  example ids: {', '.join(map(str, diag['examples']))}")
    for name, rate in sorted(diag["rates"].items(), key=lambda kv: -kv[1]):
        print(f"      {rate:6.1%}  {name}")
    if diag["unmatched_examples"]:
        print(f"  unmatched examples: {', '.join(map(str, diag['unmatched_examples']))}")
    ok = diag["total"] > 0 and diag["matched"] / diag["total"] >= min_rate
    if not ok:
        print(f"  MAPPING FAILED: under {min_rate:.0%} of sequences could be tied to a genome.")
        print("  Per-clade D cannot be computed without knowing which genome each sequence is "
              "from.\n  The example ids above show the convention actually in use — the resolver "
              "needs a\n  strategy for it before this analysis means anything.")
    return ok
