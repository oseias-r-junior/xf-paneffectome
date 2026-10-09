#!/usr/bin/env python3
"""Compare Prokka gene calls for Temecula1 against the official NCBI annotation (PDxxxx locus tags).

Question answered, gene by gene: did Prokka/Prodigal call the SAME gene the official annotation has,
or did it call a different start, a different stop, split it into fragments, or miss it?

This tests gene CALLS (coordinates), not names. Prokka --proteins only changes names, so a gene
that Prodigal fragmented stays fragmented regardless of the reference-protein setting.

Run from the project root, in the xf_snake env (needs biopython):
    python scripts/fig1_pangenome/10_check_annotation_vs_refseq.py
    python scripts/fig1_pangenome/10_check_annotation_vs_refseq.py --genes PD0540 PD0731

Outputs (qc/): annotation_vs_refseq_temecula1.tsv (every official CDS) and a summary on stdout.
"""
import argparse
import glob
import os
import sys
from collections import Counter

from Bio import SeqIO

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def read_prokka_cds(gff):
    """Return {seqid: [(start, end, strand, id)]} with 1-based inclusive coordinates."""
    cds = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            cds.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], attrs.get("ID", "?")))
    return cds


def read_refseq_cds(gbff, seqids):
    """Official CDS features (pseudogenes have no CDS feature and are skipped)."""
    out = []
    for rec in SeqIO.parse(gbff, "genbank"):
        if rec.id not in seqids:
            continue
        for ft in rec.features:
            if ft.type != "CDS" or "pseudo" in ft.qualifiers or "pseudogene" in ft.qualifiers:
                continue
            q = ft.qualifiers
            pd_id = (q.get("old_locus_tag") or q.get("locus_tag") or ["?"])[0]
            out.append({
                "seqid": rec.id,
                "pd": pd_id,
                "locus_tag": (q.get("locus_tag") or ["?"])[0],
                "product": (q.get("product") or [""])[0],
                "start": int(ft.location.start) + 1,
                "end": int(ft.location.end),
                "strand": "+" if ft.location.strand == 1 else "-",
            })
    return out


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def classify(ref, hits):
    r_len = ref["end"] - ref["start"] + 1
    if not hits:
        return "missing", "", 0
    if len(hits) > 1:
        return f"fragmented_into_{len(hits)}", ";".join(f"{h[0]}-{h[1]}" for h in hits), 0
    s, e, _, _ = hits[0]
    # The stop codon is the fixed end of a CDS: right end on '+', left end on '-'.
    same_stop = (e == ref["end"]) if ref["strand"] == "+" else (s == ref["start"])
    same_start = (s == ref["start"]) if ref["strand"] == "+" else (e == ref["end"])
    p_len = e - s + 1
    delta_aa = (p_len - r_len) // 3
    if same_stop and same_start:
        return "identical", f"{s}-{e}", 0
    if same_stop:
        return ("start_differs_longer" if delta_aa > 0 else "start_differs_shorter"), f"{s}-{e}", delta_aa
    return "stop_differs", f"{s}-{e}", delta_aa


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gff", default=os.path.join(REPO, "annotation/prokka/GCF_000007245/GCF_000007245.gff"))
    ap.add_argument("--gbff", default=None, help="official GenBank; default: the NCBI download made by rule reference_proteins")
    ap.add_argument("--out", default=os.path.join(REPO, "qc/annotation_vs_refseq_temecula1.tsv"))
    ap.add_argument("--genes", nargs="*", default=["PD0540"], help="PD locus tags to print in detail")
    ap.add_argument("--min-overlap", type=float, default=0.3,
                    help="fraction of the shorter feature that must overlap to count as a hit (default 0.3)")
    a = ap.parse_args()

    gbff = a.gbff
    if gbff is None:
        c = glob.glob(os.path.join(REPO, "annotation/refs_tmp/ncbi_dataset/data/GCF_000007245*/genomic.gbff"))
        if not c:
            sys.exit("official GenBank not found; run rule reference_proteins or pass --gbff")
        gbff = c[0]

    prokka = read_prokka_cds(a.gff)
    refs = read_refseq_cds(gbff, set(prokka))
    if not refs:
        sys.exit("no official CDS matched the Prokka sequence IDs - are these the same assembly?")

    rows, counts = [], Counter()
    for ref in refs:
        hits = []
        for s, e, strand, pid in prokka.get(ref["seqid"], []):
            if strand != ref["strand"]:
                continue
            ov = overlap(ref["start"], ref["end"], s, e)
            if ov >= a.min_overlap * min(ref["end"] - ref["start"] + 1, e - s + 1):
                hits.append((s, e, strand, pid))
        hits.sort()
        cls, prokka_coords, delta = classify(ref, hits)
        cls_group = "fragmented" if cls.startswith("fragmented") else cls
        counts[cls_group] += 1
        r_aa = (ref["end"] - ref["start"] + 1) // 3 - 1
        rows.append((ref["pd"], ref["locus_tag"], ref["product"], r_aa, f'{ref["start"]}-{ref["end"]}',
                     ref["strand"], cls, prokka_coords, delta))

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("pd_id\tlocus_tag\tproduct\trefseq_aa\trefseq_coords\tstrand\tclass\tprokka_coords\tdelta_aa\n")
        for r in sorted(rows, key=lambda x: -x[3]):
            fh.write("\t".join(map(str, r)) + "\n")

    n = len(rows)
    print(f"Official CDS compared: {n}   (Prokka CDS: {sum(len(v) for v in prokka.values())})")
    for k in ("identical", "start_differs_longer", "start_differs_shorter", "stop_differs", "fragmented", "missing"):
        print(f"  {k:24s}{counts[k]:6d}  {100 * counts[k] / n:5.1f}%")

    print("\nLongest 15 official genes (where fragmentation matters most):")
    for r in sorted(rows, key=lambda x: -x[3])[:15]:
        print(f"  {r[0]:8s} {r[3]:5d} aa  {r[6]:24s} {r[2][:50]}")

    for g in a.genes:
        sel = [r for r in rows if r[0] == g or r[1] == g]
        print(f"\n{g}:")
        print("  " + ("\n  ".join(
            f"official {r[3]} aa at {r[4]} ({r[5]}) -> {r[6]}; Prokka {r[7] or 'no call'}; delta {r[8]:+d} aa"
            for r in sel) if sel else "not found among official CDS (pseudogene, or different locus-tag style)"))
    print(f"\nFull table: {a.out}")


if __name__ == "__main__":
    main()
