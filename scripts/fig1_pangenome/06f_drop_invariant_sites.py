#!/usr/bin/env python3
"""Drop invariant columns from a FASTA alignment so IQ-TREE can use the +ASC ascertainment correction.

IQ-TREE aborts with "Invalid use of +ASC because of N invariant sites in the alignment" when a SNP-only
alignment still contains constant columns. The masked recombination-free alignments are SNP-only by
construction but are not perfectly clean (the conservative one has 5 invariant columns).

A column is invariant when it has at most ONE distinct state among the non-missing characters
(A/C/G/T; gaps, N and other ambiguity codes count as missing), the same notion IQ-TREE uses.
Columns with no information at all are dropped too.

Usage:  python 06f_drop_invariant_sites.py --input masked/x.aln --output masked/x.snp.aln
Prints the number of columns kept and dropped (record both in the Methods).
"""
import argparse
import sys

STATES = set("ACGT")


def read_fasta(path):
    names, seqs, cur = [], [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                seqs.append([])
                cur = seqs[-1]
            elif line.strip() and cur is not None:
                cur.append(line.strip())
    seqs = ["".join(s).upper() for s in seqs]
    if not names:
        sys.exit(f"no sequences read from {path}")
    n = len(seqs[0])
    bad = [names[i] for i, s in enumerate(seqs) if len(s) != n]
    if bad:
        sys.exit(f"not an alignment: {len(bad)} sequences differ in length from the first ({n}); e.g. {bad[:3]}")
    return names, seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()

    names, seqs = read_fasta(a.input)
    n_cols = len(seqs[0])
    keep = []
    for j in range(n_cols):
        col = {s[j] for s in seqs} & STATES
        if len(col) > 1:
            keep.append(j)

    with open(a.output, "w") as out:
        for name, s in zip(names, seqs):
            out.write(f">{name}\n{''.join(s[j] for j in keep)}\n")

    print(f"{a.input}: {len(names)} sequences, {n_cols} columns -> kept {len(keep)} variable, "
          f"dropped {n_cols - len(keep)} invariant/uninformative", file=sys.stderr)
    if not keep:
        sys.exit("no variable columns left; refusing to write an empty alignment")


if __name__ == "__main__":
    main()
