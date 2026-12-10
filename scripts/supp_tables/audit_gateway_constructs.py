#!/usr/bin/env python3
"""Audit a MultiSite Gateway construct: is the tag in frame, and is the insert intact?

Written for the Xyp constructs made in the Grefen pUBN/pUBC destination vectors, but it takes
any GenBank destination vector plus an insert sequence. It runs the four checks that settle
whether a construct can express the intended fusion:

  1. ORF identity   - translate the insert from its start codon and compare with the reference
                      CDS; report any internal insertion/deletion and whether it shifts the frame
  2. Frame          - count nucleotides from the translation start to the tag's first codon and
                      take it modulo 3 (the tag and att positions are read from the vector, not
                      assumed)
  3. First stop     - where translation actually terminates in that frame
  4. Amplicon size  - expected PCR product on the real template vs the size recorded in the
                      design sheet

Usage (PD0540 example, reproduces CONSTRUCT_AUDIT_PD0540.md):
    python audit_gateway_constructs.py --example pd0540

For a new construct:
    python audit_gateway_constructs.py \
        --vector path/to/pUBC-GFP-Dest.gb --tag GFP --terminus C \
        --insert-fasta insert.fa --reference-cds cds.fa

The vector needs the tag and the att sites as features (any of /label, /gene, /note, /product);
pass --tag-coords and --att-coords to override when the annotation is missing.
"""
import argparse
import re
import sys
from pathlib import Path

ATTB1 = "ACAAGTTTGTACAAAAAAGCAGGCT"
ATTB2 = "ACCCAGCTTTCTTGTACAAAGTGGT"
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
_B = "TCAG"
CODONS = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: aa for i, aa in
          enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s, stop_at_stop=False):
    out = []
    for i in range(0, len(s) - 2, 3):
        aa = CODONS.get(s[i:i + 3].upper(), "X")
        out.append(aa)
        if stop_at_stop and aa == "*":
            break
    return "".join(out)


def read_fasta_one(path):
    s = "".join(ln.strip() for ln in Path(path).read_text().splitlines()
                if not ln.startswith(">"))
    return re.sub(r"[^A-Za-z]", "", s).upper()


def parse_genbank(path):
    txt = Path(path).read_text(encoding="utf-8", errors="replace")
    seq = ""
    if "ORIGIN" in txt:
        body = txt.split("ORIGIN", 1)[1]
        seq = "".join(re.findall(r"[ACGTacgt]", re.sub(r"\d", "", body))).upper()
    feats, cur = [], None
    block = txt.split("FEATURES", 1)[1].split("ORIGIN", 1)[0] if "FEATURES" in txt else ""
    for ln in block.splitlines():
        m = re.match(r"^ {2,7}(\S+)\s+(\S.*)$", ln)
        if m:
            if cur:
                feats.append(cur)
            cur = {"type": m.group(1), "loc": m.group(2).strip(), "quals": []}
        elif cur is not None and ln.strip().startswith("/"):
            cur["quals"].append(ln.strip())
    if cur:
        feats.append(cur)
    for f in feats:
        nums = [int(x) for x in re.findall(r"\d+", f["loc"])]
        f["start"], f["end"] = (min(nums), max(nums)) if nums else (0, 0)
        f["complement"] = "complement" in f["loc"]
        f["label"] = ""
        for q in f["quals"]:
            if q.split("=")[0] in ("/label", "/gene", "/product", "/note"):
                f["label"] = q.split("=", 1)[-1].strip('"')
                break
    return seq, feats


def find_feature(feats, pattern):
    hits = [f for f in feats if re.search(pattern, f["label"], re.I)]
    return hits[0] if hits else None


def indel_report(insert_orf_region, reference_cds):
    """Longest common prefix, then re-anchor to find a single internal indel."""
    pre = 0
    while (pre < min(len(insert_orf_region), len(reference_cds))
           and insert_orf_region[pre] == reference_cds[pre]):
        pre += 1
    if pre >= len(reference_cds) - 3:
        return pre, 0, ""
    probe = insert_orf_region[pre:pre + 30]
    best = (pre, 0)
    for k in range(pre, len(reference_cds) - 5):
        n = 0
        while (n < len(probe) and pre + n < len(insert_orf_region)
               and k + n < len(reference_cds)
               and reference_cds[k + n] == probe[n]):
            n += 1
        if n > best[1]:
            best = (k, n)
    return pre, best[0] - pre, reference_cds[pre:best[0]]


def audit(vector_gb, tag_pattern, terminus, insert, reference_cds,
          recorded_size=None, tag_coords=None, att_coords=None, start_motif=None):
    vseq, feats = parse_genbank(vector_gb)
    print(f"vector {Path(vector_gb).name}: {len(vseq)} bp")

    if tag_coords:
        tag_s, tag_e = tag_coords
    else:
        f = find_feature(feats, tag_pattern)
        if not f:
            sys.exit(f"tag matching /{tag_pattern}/ not found; pass --tag-coords")
        tag_s, tag_e = f["start"], f["end"]
    print(f"  tag {tag_pattern}: {tag_s}..{tag_e} ({tag_e - tag_s + 1} nt)")

    r1 = find_feature(feats, "attR1") or {}
    r2 = find_feature(feats, "attR2") or {}
    if att_coords:
        r1_s, r2_e = att_coords
    else:
        r1_s, r2_e = r1.get("start"), r2.get("end")
    print(f"  attR1 starts at {r1_s}; attR2 ends at {r2_e}")

    # ---- 1. ORF identity
    motif = start_motif or reference_cds[:12]
    i_atg = insert.find(motif)
    if i_atg < 0:
        sys.exit("the insert does not contain the reference start motif "
                 f"{motif!r}; pass --start-motif")
    i_b2 = insert.find(ATTB2)
    orf_region = insert[i_atg:i_b2 if i_b2 > 0 else len(insert)]
    pre, dele, block = indel_report(orf_region, reference_cds)
    prot = translate(insert[i_atg:], stop_at_stop=True)
    ref_prot = translate(reference_cds, stop_at_stop=True).rstrip("*")
    print(f"\n1. ORF identity")
    print(f"   insert ORF: {len(prot.rstrip('*'))} aa; reference: {len(ref_prot)} aa; "
          f"identical: {prot.rstrip('*') == ref_prot}")
    if dele:
        print(f"   internal deletion of {dele} nt at reference position {pre + 1}..{pre + dele}"
              f"  ({dele} mod 3 = {dele % 3} -> "
              f"{'in-frame' if dele % 3 == 0 else 'FRAMESHIFT'})")
        print(f"   deleted block: {block}")
        print(f"   5' junction: ...{reference_cds[max(0, pre - 12):pre]}|"
              f"{reference_cds[pre:pre + 12]}...")
    elif prot.rstrip("*") != ref_prot:
        print(f"   differs without a single clean indel; first mismatch at nt {pre + 1}")

    # ---- 2. frame
    print(f"\n2. Frame")
    if terminus.upper() == "C":
        linker = vseq[r2_e:tag_s - 1]
        n = (i_b2 + 25 - i_atg) + len(linker)
        print(f"   vector linker attB2 -> tag: {len(linker)} nt  {linker}")
        print(f"   insert ATG -> tag ATG: {n} nt; {n} mod 3 = {n % 3}  ->  "
              + ("TAG IN FRAME" if n % 3 == 0 else f"TAG OUT OF FRAME by +{n % 3}"))
        fusion = insert[i_atg:i_b2 + 25] + linker + vseq[tag_s - 1:tag_e]
    else:
        linker = vseq[tag_e:r1_s - 1]
        d = r1_s - tag_s
        print(f"   tag ATG -> attB1 start: {d} nt; {d} mod 3 = {d % 3}  ->  "
              + ("attB1 IN FRAME with the tag" if d % 3 == 0 else "attB1 OUT OF FRAME"))
        print(f"   linker tag -> attB1: {linker} ({translate(linker)})")
        entry = ATTB1 + insert[insert.find(ATTB1) + 25:] if ATTB1 in insert else insert
        fusion = vseq[tag_s - 1:tag_e] + linker + entry
    # ---- 3. first stop
    p = translate(fusion, stop_at_stop=True)
    print(f"\n3. First stop in that frame")
    print(f"   translation terminates after {len(p.rstrip('*'))} aa "
          f"{'(stop reached)' if p.endswith('*') else '(no stop in the region examined)'}")
    print(f"   {p[:120]}")

    # ---- 4. amplicon size
    print(f"\n4. Amplicon size")
    print(f"   insert as given: {len(insert)} nt")
    if recorded_size:
        print(f"   size recorded in the design sheet: {recorded_size} nt "
              f"-> difference {len(insert) - recorded_size} nt")
    if dele:
        print(f"   expected on the real template: {len(insert) + dele} nt "
              f"(the recorded insert is {dele} nt short)")


EXAMPLES = {
    "pd0540": dict(
        tag_pattern="GFP", terminus="C", recorded_size=337,
        insert=("GGGGACAAGTTTGTACAAAAAAGCAGGCTTCGCCCTATTTCGGGTCAGGACAGGAACTTCCGGAGTCGCGACC"
                "ATGAAACTGAAGTACCTAGTGATGCTCATGCTGGTCCCCGCTGTTGTGGGAGTCGCCGTGCCAAGTGCTCTGGCT"
                "CAAGCCCCCAAGGCATCGTCGACCGCTACTGAAATGCAACAGCCAGCCTCTCCTTCTACAAGAAGCATCGTTCTC"
                "ATTCTGCTAAGCCCATGAGCACTGGCAGTGCTACTGCGCCCACGAAGGAAGCAGAAGAGAACACCTCTGCTACCC"
                "GTCGCTCTAGACCCAGCTTTCTTGTACAAAGTGGTCCCC"),
        reference_cds=("ATGAAACTGAAGTACCTAGTGATGCTCATGCTGGTCCCCGCTGTTGTGGGAGTCGCCGTGCCA"
                       "AGTGCTCTGGCTCAAGCCCCCAAGGCATCGTCGACCGCTACTGAAATGCAACAGCCAGCCTCT"
                       "CCTTCTACCGACATGCCTACTAATTCCGAGGGGCAGGGTATGGGTGAGCACACGGGTGAGCAC"
                       "AAAGTAAGAAAAAGCAAGAAGCATCGTTCTCATTCTGCTAAGCCCATGAGCACTGGCAGTGCT"
                       "ACTGCGCCCACGAAGGAAGCAGAAGAGAACACCTCTGCTACCCGTTGA"),
    ),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vector", help="destination vector in GenBank format")
    ap.add_argument("--tag", default="GFP", help="regex matched against feature labels")
    ap.add_argument("--terminus", choices=list("NC"), default="C",
                    help="N for an N-terminal tag (pUBN), C for a C-terminal tag (pUBC)")
    ap.add_argument("--insert-fasta")
    ap.add_argument("--reference-cds")
    ap.add_argument("--recorded-size", type=int)
    ap.add_argument("--start-motif")
    ap.add_argument("--tag-coords", type=int, nargs=2)
    ap.add_argument("--att-coords", type=int, nargs=2,
                    metavar=("ATTR1_START", "ATTR2_END"))
    ap.add_argument("--example", choices=sorted(EXAMPLES))
    a = ap.parse_args()

    if a.example:
        ex = EXAMPLES[a.example]
        if not a.vector:
            sys.exit("--example still needs --vector (the .gb file is not redistributed here)")
        audit(a.vector, ex["tag_pattern"], ex["terminus"], ex["insert"],
              ex["reference_cds"], recorded_size=ex["recorded_size"],
              tag_coords=a.tag_coords, att_coords=a.att_coords)
        return
    if not (a.vector and a.insert_fasta and a.reference_cds):
        sys.exit("need --vector, --insert-fasta and --reference-cds (or --example)")
    audit(a.vector, a.tag, a.terminus, read_fasta_one(a.insert_fasta),
          read_fasta_one(a.reference_cds), recorded_size=a.recorded_size,
          tag_coords=a.tag_coords, att_coords=a.att_coords, start_motif=a.start_motif)


if __name__ == "__main__":
    main()
