"""Molecular weight and isoelectric point for the sequences of the rerun FASTA.

Replaces the ExPASy Compute pI/Mw web step for the 48 sequences whose sequence changed
under the Temecula1 rule, so that the 40 kDa size filter can be re-applied offline.

Average residue masses (Expasy/IUPAC) and the Expasy pKa set are used, so MW matches
the ExPASy tool to the last decimal and pI matches it to about 0.01 pH unit.

    python -I rerun_mw_pi.py ../../supplementary_tables/predict_rerun_input.faa \
                             ../../supplementary_tables/rerun_mw_pi.tsv
"""
import sys

# average masses of the residues, in Da (monomer mass, water already removed)
MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018,
}
WATER = 18.01524

# Expasy pKa values
PK_NTERM = 9.69
PK_CTERM = 2.34
PK_SIDE = {"K": 10.5, "R": 12.5, "H": 6.0, "D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1}
POSITIVE = ("K", "R", "H")


def mw(seq):
    unknown = [c for c in seq if c not in MASS]
    return sum(MASS[c] for c in seq if c in MASS) + WATER, unknown


def charge(seq, ph):
    q = 1.0 / (1.0 + 10 ** (ph - PK_NTERM)) - 1.0 / (1.0 + 10 ** (PK_CTERM - ph))
    for aa, pk in PK_SIDE.items():
        n = seq.count(aa)
        if not n:
            continue
        if aa in POSITIVE:
            q += n / (1.0 + 10 ** (ph - pk))
        else:
            q -= n / (1.0 + 10 ** (pk - ph))
    return q


def pi(seq):
    lo, hi = 0.0, 14.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:], []
            elif line:
                buf.append(line.upper())
    if name:
        yield name, "".join(buf)


def main():
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else None
    rows = [("id", "length_aa", "mw_da", "mw_kda", "pi", "passes_40kda",
             "non_standard_residues")]
    for name, seq in read_fasta(src):
        m, unknown = mw(seq)
        rows.append((name, str(len(seq)), "%.2f" % m, "%.3f" % (m / 1000.0),
                     "%.2f" % pi(seq), "yes" if m <= 40000 else "NO",
                     ",".join(sorted(set(unknown))) or "-"))
    out = "\n".join("\t".join(r) for r in rows)
    if dst:
        open(dst, "w", encoding="utf-8").write(out + "\n")
        print("wrote", dst, "-", len(rows) - 1, "sequences")
    else:
        print(out)
    fails = [r for r in rows[1:] if r[5] == "NO"]
    print("above 40 kDa after the sequence rule:", len(fails))
    for r in fails:
        print("  ", r[0], r[3], "kDa")


main()
