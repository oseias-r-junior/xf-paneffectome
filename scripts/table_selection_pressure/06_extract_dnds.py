#!/usr/bin/env python3
"""Extract dN/dS (omega) from the codeml run that already exists in snp_analysis/dnds_results/.

codeml was run previously (3169 of 4288 genes), so nothing is recomputed here — this only reads
the results. The output feeds two places: the selection-pressure table (script 03) and the
`selection` axis of the prioritisation score, where 99 of 421 candidates are currently sitting on
a neutral placeholder because omega was never pulled out of these files.

FORMAT AUTO-DETECTION
---------------------
The layout of `dnds_results/` is not documented anywhere in this repo, and codeml can be driven in
several modes that write quite different output. Rather than guess one and silently produce an
empty table, this script tries the known shapes in order and reports which matched:

  1. a tabular summary (*.csv / *.tsv) that already has a gene column and an omega column;
  2. codeml's ML output (`mlc`, `*.out`, `*.txt`) with an `omega (dN/dS) =  X` line, which is what
     the M0 single-ratio model writes;
  3. the same files in pairwise mode (runmode -2), whose lines look like
     `t= 0.08  S= 300.4  N= 600.6  dN/dS=  0.1234  dN = 0.0045  dS = 0.0365`. Pairwise output has
     one value PER PAIR of sequences, so these are summarised per gene (median across pairs) and
     the per-pair spread is reported, because a median of hundreds of pairwise ratios is a
     different quantity from a single ML estimate and should not be labelled identically.

If none match, the script prints the directory tree and the head of a few files and stops, so the
format can be added in one pass instead of being inferred wrongly.

INTERPRETING OMEGA, BRIEFLY. omega < 1 is purifying selection, which is the overwhelmingly common
result for real genes; omega > 1 over a whole gene is rare and is a strong claim. A gene-wide
omega averages over sites and over the tree, so it is insensitive to selection acting on a few
residues — an effector under host-driven selection at its binding interface can easily show
omega < 1 overall. Read a low omega as "no gene-wide signal", not as "not under selection". Also
beware very low dS: omega is a ratio, and when dS approaches zero the estimate is unstable, so
`dS` and a `low_dS` flag are carried through rather than dropped.

Run on: the cluster, from the project root.
    micromamba activate xf_snake
    python scripts/table_selection_pressure/06_extract_dnds.py \
        --dnds-dir data/table_selection_pressure/snp_analysis/snp_analysis/dnds_results
"""
import argparse
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _tajima_core import XYPS, norm_gene  # noqa: E402

# Roary cluster names for genes with no annotation symbol. The candidates are hypothetical
# proteins by construction, so this is what they will be called in the codeml output.
RE_GROUP = re.compile(r"^group_\d+$")

# `omega (dN/dS) =   0.12345`  — M0 / site models
RE_OMEGA = re.compile(r"omega\s*\(dN/dS\)\s*=\s*([0-9.eE+-]+)")
# `t= 0.08  S= 300.4  N= 600.6  dN/dS=  0.1234  dN = 0.0045  dS = 0.0365` — pairwise
RE_PAIR = re.compile(
    r"dN/dS\s*=\s*([0-9.eE+-]+).*?dN\s*=\s*([0-9.eE+-]+).*?dS\s*=\s*([0-9.eE+-]+)")
# `tree length for dN` / `dS` blocks appear in some M0 outputs
RE_TREE_DN = re.compile(r"tree length for dN:\s*([0-9.eE+-]+)")
RE_TREE_DS = re.compile(r"tree length for dS:\s*([0-9.eE+-]+)")

GENE_COLS = ["gene", "Gene", "locus_tag", "LocusTag", "cluster", "Cluster", "name", "Name", "id"]
OMEGA_COLS = ["omega", "dN/dS", "dNdS", "dn_ds", "dnds", "w", "dN_dS", "DnDs"]
LOW_DS = 0.001          # codeml's dS floor; at or below it, omega is not an estimate
DS_SATURATED = 50.0     # codeml writes dS = 99 when synonymous sites are saturated
MIN_N_SEQS = 80         # clusters with fewer sequences are not 103-genome alignments
# Minimum fraction of rows with dS > dN before dN and dS are trusted enough to recompute omega
# from them. Exposed as --min-ds-gt-dn because the right value depends on whether the file
# covers the core genome or the whole pan-genome; accessory clusters push the fraction down.
MIN_DS_GT_DN = 0.80


def _first(cols, candidates):
    low = {str(c).strip().lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in low:
            return low[cand.lower()]
    return None


def try_tables(d):
    """Shape 1: a summary table that already holds omega per gene.

    Column names are matched by candidate list, which is guesswork, so the choice is PRINTED and
    then CHECKED against the identity omega = dN/dS. On the first real run the chosen "omega"
    column turned out to hold dS (omega equalled dS in every row, and groL reported omega = 2.94
    with dN = 0.23 and dS = 2.94, which is 0.078, not 2.94). Nothing about that is visible in the
    numbers alone — they are all plausible — so without this check a column of dS values would
    have gone into the table labelled dN/dS.
    """
    out = []
    for f in sorted(list(d.rglob("*.csv")) + list(d.rglob("*.tsv"))):
        try:
            df = pd.read_csv(f, sep=None, engine="python")
        except Exception:
            continue
        gc, oc = _first(df.columns, GENE_COLS), _first(df.columns, OMEGA_COLS)
        if not gc or not oc:
            continue
        dnc, dsc = _first(df.columns, ["dN", "dn"]), _first(df.columns, ["dS", "ds"])
        print(f"\n  {f.name}: columns = {list(df.columns)}")
        print(f"    gene <- {gc!r}   omega <- {oc!r}   dN <- {dnc!r}   dS <- {dsc!r}")

        sl = pd.DataFrame({"gene": df[gc].astype(str),
                           "omega": pd.to_numeric(df[oc], errors="coerce")})
        for name, c in (("dN", dnc), ("dS", dsc)):
            sl[name] = pd.to_numeric(df[c], errors="coerce") if c else np.nan
        sl["source_file"] = f.name
        sl["method"] = "summary table"
        # Carried through as diagnostics: an `error` column means the wrapper recorded per-gene
        # failures, and a gene that errored has no estimate regardless of what its row contains.
        for extra, cands in (("n_seqs", ["n_seqs", "n_sequences", "nseq"]),
                             ("run_error", ["error", "err", "status"])):
            c = _first(df.columns, cands)
            if c:
                sl[extra] = df[c]

        # Rows the original wrapper recorded as failed are dropped BEFORE the plausibility
        # checks. A failed codeml run still writes a row, and whatever is in it is not an
        # estimate — including those rows dragged the "dS > dN" fraction down to 73% and made the
        # gate reject columns that are fine for the genes that actually ran.
        if "run_error" in sl:
            # Defensive: a blank cell can arrive as NaN, as "" or as the string "nan" depending on
            # the column's inferred dtype, and getting this wrong flagged all 4288 rows as failed
            # on the real file. isna() is checked first so the string conversion only ever sees
            # real content.
            raw_err = sl["run_error"]
            bad = ~raw_err.isna()
            if bad.any():
                txt = raw_err.fillna("").astype(str).str.strip().str.lower()
                bad = bad & ~txt.isin(["", "nan", "none", "ok", "0", "false", "-"])
            if bad.any():
                print(f"    {int(bad.sum())}/{len(sl)} rows carry an error from the original run "
                      f"and are excluded from the column checks")
                sl = sl[~bad].copy()
                df = df.loc[sl.index]

        sl = check_omega_identity(sl, oc, dnc, dsc, df)
        if sl is not None:
            out.append(sl.dropna(subset=["omega"]))
    return pd.concat(out, ignore_index=True) if out else None


def _name_score(w, n, s):
    """How much do these three column names look like omega, dN and dS respectively?

    +1 for each name that matches the role it is being given, -1 for one that clearly matches a
    DIFFERENT role (a column called `dS` being assigned to omega). Used only to break the tie
    between the arithmetically equivalent permutations of omega = dN/dS.
    """
    def role(c):
        t = re.sub(r"[^a-z]", "", str(c).lower())
        if t in ("dn", "dnonly", "ka"):
            return "dN"
        if t in ("ds", "dsonly", "ks"):
            return "dS"
        if t in ("omega", "w", "dnds", "dndsratio", "kaks", "ratio"):
            return "omega"
        return None

    score = 0
    for col, want in ((w, "omega"), (n, "dN"), (s, "dS")):
        r = role(col)
        if r == want:
            score += 1
        elif r is not None:
            score -= 1
    return score


def check_omega_identity(sl, oc, dnc, dsc, raw):
    """Verify omega == dN/dS; if not, try to find the columns that do satisfy it."""
    ok = sl.dropna(subset=["omega", "dN", "dS"])
    ok = ok[ok["dS"] > LOW_DS]
    if len(ok) < 20:
        print("    (too few complete rows to check omega = dN/dS — values taken on trust)")
        return sl

    agree = np.isclose(ok["omega"], ok["dN"] / ok["dS"], rtol=0.02, atol=1e-4).mean()
    if agree > 0.95:
        print(f"    check: omega = dN/dS holds in {agree:.1%} of rows.")
        return sl

    print(f"    CHECK FAILED: omega = dN/dS holds in only {agree:.1%} of rows.")
    if np.isclose(ok["omega"], ok["dS"], rtol=1e-6).mean() > 0.95:
        print(f"    The column chosen as omega ({oc!r}) actually holds dS.")

    # Try every numeric triple and keep those satisfying the identity.
    #
    # The identity alone is NOT enough to identify the columns: if w = n/s holds, then
    # s = n/w holds too, so the permutation (omega<-dS, dN<-dN, dS<-omega) is equally valid
    # arithmetically. A first version of this check "recovered" exactly that wrong triple on a
    # test file. Candidates are therefore scored by how much their column NAMES look like what
    # they are being assigned to, with the identity as the filter rather than the decision.
    num = [c for c in raw.columns if pd.to_numeric(raw[c], errors="coerce").notna().sum() > 20]
    valid = []
    for w in num:
        for n in num:
            for s in num:
                if len({w, n, s}) < 3:
                    continue
                W, N, S = (pd.to_numeric(raw[c], errors="coerce") for c in (w, n, s))
                msk = S > LOW_DS
                if msk.sum() < 20:
                    continue
                r = np.isclose(W[msk], N[msk] / S[msk], rtol=0.02, atol=1e-4).mean()
                if r > 0.95:
                    valid.append((_name_score(w, n, s), r, w, n, s))

    if valid:
        valid.sort(reverse=True)
        if len(valid) > 1:
            print(f"    {len(valid)} column triples satisfy the identity (it is symmetric, so "
                  f"this is expected); choosing by column name:")
            for sc, r, w, n, s in valid[:4]:
                print(f"        name-score {sc:+d}  omega<-{w!r} dN<-{n!r} dS<-{s!r}")
        sc, r, w, n, s = valid[0]
        if sc <= 0:
            print("    None of them has column names that clearly mean omega/dN/dS, so the choice")
            print("    would be a guess. Refusing — pass the right columns explicitly.")
            return None
        print(f"    RECOVERED: omega <- {w!r}, dN <- {n!r}, dS <- {s!r} "
              f"(identity holds in {r:.1%} of rows).")
        sl["omega"] = pd.to_numeric(raw[w], errors="coerce")
        sl["dN"] = pd.to_numeric(raw[n], errors="coerce")
        sl["dS"] = pd.to_numeric(raw[s], errors="coerce")
        return sl

    print("    No combination of columns in this file satisfies omega = dN/dS.")

    # Last resort: if dN and dS themselves look like substitution rates, the ratio can simply be
    # recomputed and the corrupt omega column discarded.
    #
    # This is what the real file turned out to need. Its `omega` column held a verbatim copy of
    # `dS` — an upstream wrapper bug, visible from the `error` column that codeml itself never
    # writes — while dN and dS were fine: recA at dN 0.0012 / dS 0.0941 gives 0.013, groL (GroEL)
    # at 0.2308 / 2.9418 gives 0.078, both exactly what strong purifying selection looks like on
    # those genes. Recomputing is therefore recovering the measurement, not inventing one; it is
    # labelled as recomputed in the `method` column so nothing downstream can mistake it for the
    # file's own value.
    if sl["dN"].notna().sum() > 20 and sl["dS"].notna().sum() > 20:
        dn, ds = sl["dN"], sl["dS"]
        # The fraction is computed over rows where BOTH values exist. Including the rows where
        # codeml never ran counted every blank as "dS <= dN" and made the gate measure how much
        # of the file is populated instead of whether the columns are sane: 3169 valued rows of
        # 4288 is 73.9%, which is precisely the "73%" that rejected a perfectly usable file.
        both = dn.notna() & ds.notna()
        n_blank = int((~both).sum())
        frac_ds_gt_dn = float((ds[both] > dn[both]).mean()) if both.any() else 0.0
        if n_blank:
            print(f"    {n_blank} row(s) have no dN/dS at all (codeml did not run for them); "
                  f"the checks\n    below use the {int(both.sum())} rows that do.")
        plausible = (dn[both].between(0, 10).mean() > 0.95
                     and ds[both].between(0, 100).mean() > 0.95
                     and frac_ds_gt_dn >= MIN_DS_GT_DN)
        if plausible:
            # Report the SAME number the gate decided on. These had drifted apart: the gate used
            # the complete-rows fraction while this line still printed the all-rows one, so a
            # file that passed at 92% was announced as passing at 68%, which reads as a bug.
            print("    dN and dS are themselves plausible substitution rates (non-negative, "
                  "dS > dN in\n"
                  f"    {frac_ds_gt_dn:.0%} of the rows that have both), so omega is RECOMPUTED "
                  "as dN/dS and the\n    file's own omega column is discarded. Flagged as "
                  "recomputed in `method`.")
            sl["omega"] = np.where(ds > LOW_DS, dn / ds.replace(0, np.nan), np.nan)
            sl["method"] = "omega recomputed as dN/dS (file's omega column was a copy of dS)"

            # Does the recomputed distribution look like a real pan-genome? Purifying selection
            # dominates any genome, so the median must sit well below 1 and only a minority of
            # clusters may exceed it. If the recomputed values fail this, the recomputation did
            # not rescue anything and the columns are wrong in some way not yet diagnosed.
            w = pd.Series(sl["omega"]).replace([np.inf, -np.inf], np.nan).dropna()
            if len(w):
                med, above = w.median(), float((w > 1).mean())
                print(f"    recomputed omega: median {med:.4f}, {above:.1%} above 1, "
                      f"5th-95th {w.quantile(.05):.4f}-{w.quantile(.95):.4f}")
                if med < 1 and above < 0.25:
                    print("    That is the shape a real pan-genome has — purifying selection "
                          "dominant, a\n    minority above 1. The recomputation is sound.")
                else:
                    print("    WARNING: that is NOT the shape a pan-genome should have. A median "
                          "near or above\n    1, or a quarter of clusters under positive "
                          "selection, means the columns are still\n    wrong. Treat these values "
                          "as unverified.")

            # dN == 0 gives omega == 0, and that is not necessarily a measurement: it is also
            # what rounding to four decimals produces for a strongly conserved gene. The two
            # cannot be told apart from this file, and the original codeml run kept only its
            # INPUTS (`codon.phy`, `pruned_tree.nwk`) plus `error.log` — no `mlc`, no `rst` — so
            # there is nothing left to verify against. The rows are therefore flagged rather than
            # trusted or discarded, and the flag travels into the output table.
            sl["omega_zero_dN"] = (dn == 0)
            zero = float((dn == 0).mean())
            if zero > 0.05:
                print(f"    NOTE: dN is exactly 0 in {zero:.0%} of rows, giving omega = 0. That "
                      f"is either a gene\n    with no non-synonymous substitutions or dN rounded "
                      f"away at four decimals; the two\n    cannot be separated from this file, "
                      f"and the original run kept no codeml output to\n    check against. Those "
                      f"rows are flagged `omega_zero_dN` — treat omega = 0 as a lower\n    bound, "
                      f"not a point estimate, and do not report it as evidence of total "
                      f"constraint.")
            return sl
        print(f"    dS > dN in {frac_ds_gt_dn:.0%} of rows, below the {MIN_DS_GT_DN:.0%} this "
              f"gate requires.")
        print("    27% of a pan-genome with dN >= dS is high but not impossible: short and")
        print("    divergent accessory clusters behave that way, and this file spans all 4288")
        print("    clusters, not just the core. The gate is a guard, not a verdict.")
        print("    To decide it, check a handful of genes against the raw codeml output:")
        print("      grep -h 'dN/dS' <dnds_logs>/recA* | head")
        print("    If dN and dS there match this file's columns, the gate is being too strict —")
        print(f"    re-run with --min-ds-gt-dn {max(0.5, frac_ds_gt_dn - 0.05):.2f} to accept "
              f"them. If they do not match,\n    the columns are shifted and recomputing would "
              f"not have helped anyway.")

    print("    Refusing to emit dN/dS from it: the values are internally inconsistent, and a")
    print("    mislabelled column would feed the prioritisation score as if it were a")
    print("    measurement. Inspect the file and pass the right columns explicitly.")
    return None


def try_codeml(d):
    """Shapes 2 and 3: codeml text output, per gene, ML or pairwise."""
    files = [f for pat in ("mlc", "*.mlc", "*.out", "*.txt", "*.codeml", "2ML.*")
             for f in d.rglob(pat)]
    files = sorted(set(files))
    if not files:
        return None

    rows = []
    for f in files:
        try:
            txt = f.read_text(errors="ignore")
        except Exception:
            continue
        # gene name: prefer the containing directory when files are all called `mlc`
        gene = f.parent.name if f.name.lower().startswith("mlc") or f.name == "mlc" else f.stem
        gene = re.sub(r"\.(fa|aln|fa\.aln|phy|nuc)$", "", gene)

        m = RE_OMEGA.search(txt)
        if m:
            dn = RE_TREE_DN.search(txt)
            ds = RE_TREE_DS.search(txt)
            rows.append(dict(gene=gene, omega=float(m.group(1)),
                             dN=float(dn.group(1)) if dn else np.nan,
                             dS=float(ds.group(1)) if ds else np.nan,
                             n_pairs=np.nan, omega_iqr=np.nan,
                             method="codeml ML (single omega)", source_file=f.name))
            continue

        pairs = RE_PAIR.findall(txt)
        if pairs:
            # Tokens are not guaranteed to be numbers: the character class in RE_PAIR accepts a
            # bare "-", which codeml writes where a pairwise estimate is undefined, and that
            # crashed float() on the first real run. Unparseable rows are dropped, not guessed.
            rows_f, bad = [], 0
            for t in pairs:
                try:
                    rows_f.append([float(x) for x in t])
                except ValueError:
                    bad += 1
            if not rows_f:
                continue
            if bad:
                print(f"    {f.name}: {bad}/{len(pairs)} pairwise rows had non-numeric "
                      f"values and were dropped")
            arr = np.array(rows_f)
            # codeml writes 99.0 (or -1) for omega when dS is ~0; those are not estimates.
            good = arr[(arr[:, 2] > LOW_DS) & (arr[:, 0] < 50)]
            use = good if len(good) else arr
            rows.append(dict(
                gene=gene, omega=float(np.median(use[:, 0])),
                dN=float(np.median(use[:, 1])), dS=float(np.median(use[:, 2])),
                n_pairs=len(arr), omega_iqr=float(np.subtract(*np.percentile(use[:, 0], [75, 25]))),
                method="codeml pairwise (median of pairs)", source_file=f.name))
    return pd.DataFrame(rows) if rows else None


def resolve_locus_tags(dnds_dir, locus_tags, explicit=None, aln_dir=None):
    """Map the PD-named alignments onto the Roary cluster names codeml used (`group_NNNN`).

    The five candidates are hypothetical proteins, so Prokka gave them no gene symbol and Roary
    filed them as `group_NNNN`. Their dN/dS is stored under that name, never under PD####, which
    is why matching by name finds the 13 reference genes and none of the candidates.

    The first attempt searched the presence/absence matrix for the string `PD0540` and found
    nothing, for a simple reason: the PD numbers are the *filenames* someone assigned to those
    alignments, they are not in the matrix at all — its cells hold Roary locus tags like
    `CFBP8416_00563`. The bridge therefore runs through the alignment CONTENTS rather than its
    name: read the locus tags inside `PD0540.fa.aln`, look them up in the matrix, and the row they
    belong to is the cluster. That also makes the mapping self-verifying, since all ~103 sequences
    should land in the same row; the agreement rate is reported.

    The matrix must come from the run that produced `dnds_results/` — this pipeline's newer Roary
    run numbers clusters differently and would map the candidates to the wrong genes silently.
    """
    print("\n--- bridging the PD-named alignments to Roary cluster names ---")
    cands = []
    if explicit:
        cands = [Path(explicit)]
    else:
        for root in (dnds_dir, dnds_dir.parent, dnds_dir.parent.parent):
            if root.is_dir():
                cands += sorted(root.glob("gene_presence_absence*.csv"))
                cands += sorted(root.glob("*/gene_presence_absence*.csv"))
    cands = [c for c in dict.fromkeys(cands) if c.exists()]
    if not cands:
        print("  No gene_presence_absence.csv found near the dN/dS directory. Pass it with")
        print("  --presence-absence. Reference genes are unaffected.")
        return {}
    if not aln_dir or not Path(aln_dir).is_dir():
        print("  No --target-aln-dir given, so the candidates' locus tags cannot be read and")
        print("  matched. Reference genes are unaffected.")
        return {}

    matrix = cands[0]
    if len(cands) > 1:
        # Auto-discovery looks in sibling directories too, so more than one matrix can turn up —
        # and picking the wrong Roary run maps the candidates to the wrong clusters silently.
        print(f"  {len(cands)} presence/absence matrices found; using the first. "
              f"Override with --presence-absence if this is the wrong run:")
        for c in cands:
            print(f"      {'->' if c == matrix else '  '} {c}")
    try:
        m = pd.read_csv(matrix, dtype=str, low_memory=False)
    except Exception as e:
        print(f"  {matrix}: unreadable ({e})")
        return {}

    # locus tag -> cluster, from every genome column of the matrix
    gene_col = m.columns[0]
    tag2cluster = {}
    for _, row in m.iterrows():
        cl = norm_gene(row[gene_col])
        for v in row.values[1:]:
            if isinstance(v, str):
                for tag in re.split(r"[\s;,|]+", v.strip()):
                    if tag and not tag.lower().startswith(("hypothetical", "putative")):
                        tag2cluster.setdefault(tag, cl)
    print(f"  {matrix}: {len(tag2cluster)} locus tags across {len(m)} clusters")

    found = {}
    for lt in locus_tags:
        hits = sorted(Path(aln_dir).glob(f"{lt}*.aln"))
        hits = [h for h in hits if "codon" not in h.name]
        if not hits:
            print(f"  {XYPS.get(lt, lt):<6s} {lt}: no alignment found in {aln_dir}")
            continue
        try:
            ids = [ln[1:].split()[0] for ln in hits[0].read_text().splitlines()
                   if ln.startswith(">")]
        except Exception as e:
            print(f"  {XYPS.get(lt, lt):<6s} {lt}: unreadable alignment ({e})")
            continue
        votes = Counter(tag2cluster[i] for i in ids if i in tag2cluster)
        if not votes:
            print(f"  {XYPS.get(lt, lt):<6s} {lt}: none of its {len(ids)} locus tags are in the "
                  f"matrix — wrong Roary run?")
            continue
        cl, n = votes.most_common(1)[0]
        frac = n / len(ids)
        flag = "" if frac >= 0.9 else f"   <- only {frac:.0%} agree, check this"
        # A cluster with a real gene symbol rather than `group_NNNN` is worth stopping on: the
        # candidates were selected as hypothetical proteins, so Roary naming one after an
        # annotation means at least one of the 103 genomes carries a named orthologue. That is
        # either information about the candidate or an annotation-transfer artefact, and the two
        # need telling apart before the gene is described as hypothetical in the paper.
        named = not RE_GROUP.match(cl)
        print(f"  {XYPS.get(lt, lt):<6s} {lt} -> {cl}  ({n}/{len(ids)} sequences){flag}"
              + ("   <- NAMED cluster, not group_NNNN" if named else ""))
        if frac >= 0.5:
            found[lt] = cl
            if named:
                print(f"         Roary names a cluster after any member's annotation, so some "
                      f"genome in\n         this cluster is annotated {cl!r}. Check whether that "
                      f"is a real orthologue\n         before calling {XYPS.get(lt, lt)} "
                      f"hypothetical.")
    if not found:
        print("  No candidate could be located. The matrix is probably from a different Roary run")
        print("  than the one that produced dnds_results/.")
    return found


def describe_failure(d):
    print(f"\nCould not recognise the contents of {d}.")
    print("\n--- directory tree (first 40 entries) ---")
    for k, f in enumerate(sorted(d.rglob("*"))):
        if k >= 40:
            print("    ...")
            break
        print(f"    {'DIR ' if f.is_dir() else '    '}{f.relative_to(d)}"
              + ("" if f.is_dir() else f"  ({f.stat().st_size} bytes)"))
    print("\n--- head of up to 3 regular files ---")
    shown = 0
    for f in sorted(d.rglob("*")):
        if f.is_file() and f.stat().st_size > 0 and shown < 3:
            print(f"\n=== {f.relative_to(d)} ===")
            try:
                print("\n".join(f.read_text(errors="ignore").splitlines()[:25]))
            except Exception as e:
                print(f"  unreadable: {e}")
            shown += 1
    print("\nSend the above and the parser gets a branch for this format. Nothing is written "
          "until then,\nbecause an empty or wrongly-keyed dN/dS table would feed straight into "
          "the prioritisation score.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dnds-dir", required=True)
    p.add_argument("--min-ds-gt-dn", type=float, default=MIN_DS_GT_DN, dest="min_ds",
                   help="Fraction of rows needing dS > dN before omega is recomputed from the "
                        "dN and dS columns [default %(default)s]")
    p.add_argument("--out", default="qc/table_selection_pressure/dnds_extracted.tsv")
    p.add_argument("--reference-genes", default="recA,recG,rpoB,rpoD,gyrA,atpD1,dnaQ,gapA,"
                                                "groL,groS,lesA,pglA,pilY1_1")
    p.add_argument("--presence-absence", default=None,
                   help="Roary gene_presence_absence.csv from the run that produced dnds_results/, "
                        "used to map the PD alignments to group_NNNN cluster names. "
                        "Auto-discovered near --dnds-dir if not given.")
    p.add_argument("--target-aln-dir", default=None,
                   help="Directory holding PD####.fa.aln. Their sequence ids are what ties the "
                        "candidates to a Roary cluster; without this the candidates cannot be "
                        "located in the codeml output.")
    a = p.parse_args()

    globals()["MIN_DS_GT_DN"] = a.min_ds

    d = Path(a.dnds_dir)
    if not d.is_dir():
        sys.exit(f"Not a directory: {d}")

    df = None
    for name, fn in (("summary table", try_tables), ("codeml text output", try_codeml)):
        df = fn(d)
        if df is not None and len(df):
            print(f"Format detected: {name} — {len(df)} gene records")
            break
        df = None
    if df is None:
        describe_failure(d)
        sys.exit(1)

    # codeml keys are Roary cluster names carrying the fasta suffix (`recA.fa`, `group_478.fa`),
    # while the alignments and the rest of this pipeline use the bare name. Normalising here is
    # what makes the join work at all — on the first real run every single target came back as
    # "not found" because `recA` was being compared against `recA.fa`.
    df["gene_raw"] = df["gene"]
    df["gene"] = df["gene"].map(norm_gene)
    before = len(df)
    df = df.drop_duplicates("gene").reset_index(drop=True)
    if before > 10 and len(df) < 0.5 * before:
        # 2754 parsed records collapsing to 1 means the gene name is being derived identically
        # for nearly every file — the naming rule does not fit this directory layout, so the
        # values are real but unattributable. Silently keeping one row would look like a result.
        top = pd.Series([g for g in df["gene"]]).head(3).tolist()
        print(f"\n  WARNING: {before} parsed records collapsed to {len(df)} after deduplicating "
              f"on gene name.")
        print(f"  Names derived: {top}")
        print("  The per-file gene name is being derived identically for most files, so the "
              "values\n  cannot be attributed to genes. Nothing here is usable until the naming "
              "rule matches\n  the directory layout — check how the files are named:")
        print("      find <dnds-dir> -type f | head -20")

    # The candidates are hypothetical proteins, so they have no gene symbol for codeml to have
    # used — they live in `group_NNNN` clusters. The bridge from PD locus tag to cluster is the
    # Roary presence/absence matrix of the run that produced these results.
    pd_map = resolve_locus_tags(Path(a.dnds_dir), list(XYPS), a.presence_absence,
                                a.target_aln_dir)
    if pd_map:
        back = {v: k for k, v in pd_map.items()}
        df["locus_tag"] = df["gene"].map(back)
        df["gene"] = df.apply(lambda r: r["locus_tag"] if pd.notna(r.get("locus_tag"))
                              else r["gene"], axis=1)

    df["label"] = df["gene"].map(lambda g: XYPS.get(g, g))
    # codeml sentinels, not estimates. dS = 99 is what it writes when synonymous sites are
    # saturated and the ratio is undefined; dS pinned at the 0.001 floor means the gene is too
    # conserved for dS to be estimated at all. Both produce an omega that looks like a number —
    # 99.0 and 0.0 respectively — and both are the absence of a measurement. They are excluded
    # here rather than at the plotting stage, so nothing downstream can pick them up.
    df["dS_saturated"] = df["dS"].ge(DS_SATURATED)
    df["dS_at_floor"] = df["dS"].le(LOW_DS)
    df["low_dS"] = df["dS_at_floor"] | df["dS"].isna()
    df["omega_reliable"] = (~df["low_dS"] & ~df["dS_saturated"]
                            & df["omega"].between(0, 50))
    n_sat, n_flo = int(df["dS_saturated"].sum()), int(df["dS_at_floor"].sum())
    if n_sat or n_flo:
        print(f"\n  codeml sentinels excluded: {n_sat} gene(s) with dS >= {DS_SATURATED} "
              f"(synonymous saturation), {n_flo} with dS at the {LOW_DS} floor.")

    # Clusters that are not 103-genome alignments at all. The file holds values for clusters with
    # n_seqs of 7 and 15, which are accessory genes present in a handful of strains; their omega
    # is estimated from a different and much smaller sample and does not belong in a distribution
    # the candidates are compared against.
    if "n_seqs" in df:
        small = df["n_seqs"].lt(MIN_N_SEQS)
        if small.any():
            print(f"  {int(small.sum())} cluster(s) have fewer than {MIN_N_SEQS} sequences and "
                  f"are marked unreliable:\n  their omega comes from a different, smaller sample "
                  f"than the candidates'.")
            df.loc[small, "omega_reliable"] = False
    if "omega_zero_dN" in df:
        # Kept usable but marked: omega = 0 from dN = 0 is a lower bound, not a point estimate.
        n0 = int(df["omega_zero_dN"].fillna(False).sum())
        if n0:
            print(f"  {n0} gene(s) have omega = 0 because dN is 0; flagged `omega_zero_dN`.")
    if "run_error" in df:
        errored = df["run_error"].notna() & (df["run_error"].astype(str).str.strip()
                                             .str.lower().isin(["", "nan", "none", "ok", "0"])
                                             == False)  # noqa: E712
        if errored.any():
            print(f"\n  {int(errored.sum())} gene(s) carry an error from the original codeml run; "
                  f"marked unreliable.")
            df.loc[errored, "omega_reliable"] = False

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, sep="\t", index=False)

    print(f"\n--- coverage ---")
    print(f"  genes with omega: {len(df)}")
    print(f"  omega unreliable (dS < {LOW_DS} or out of range): {int((~df.omega_reliable).sum())}")
    good = df[df.omega_reliable]
    if len(good):
        print(f"  omega distribution: median {good.omega.median():.4f}, "
              f"5th {good.omega.quantile(.05):.4f}, 95th {good.omega.quantile(.95):.4f}")
        above = good[good.omega > 1]
        print(f"  omega > 1: {len(above)}/{len(good)} ({len(above) / len(good):.1%})")
        if len(above) / len(good) > 0.25:
            print("    That fraction is implausibly high for real genes — a quarter of a genome")
            print("    does not evolve under positive selection. Suspect very low dS inflating")
            print("    the ratio, or a misread column, before using these values.")

    print("\n--- the genes this table needs ---")
    wanted = list(XYPS) + [g for g in a.reference_genes.split(",") if g]
    found = df.set_index("gene")
    miss = []
    for g in wanted:
        if g in found.index:
            r = found.loc[g]
            flag = "" if r.omega_reliable else "   <- UNRELIABLE (dS too low)"
            extra = (f"  n_pairs={int(r.n_pairs)}" if np.isfinite(r.get("n_pairs", np.nan)) else "")
            print(f"  {r.label:<10s} omega={r.omega:8.4f}  dN={r.dN if np.isfinite(r.dN) else float('nan'):8.4f}"
                  f"  dS={r.dS if np.isfinite(r.dS) else float('nan'):8.4f}{extra}{flag}")
        else:
            miss.append(XYPS.get(g, g))
    if miss:
        print(f"\n  NOT FOUND in the codeml output: {', '.join(miss)}")
        print("  codeml covered 3169 of 4288 genes, so absence here is expected for some and is")
        print("  not a result. In the prioritisation score these must stay flagged as missing")
        print("  rather than be filled with a neutral value that then reads as a measurement.")

    print(f"\n-> {a.out}")
    print("\nNext: re-run scripts/fig3_xyp_infocard/03_prioritisation_score.py so the `selection`")
    print("axis uses these values instead of the neutral placeholder, and scripts/"
          "table_selection_pressure/03_build_table.py to assemble the table.")


if __name__ == "__main__":
    main()
