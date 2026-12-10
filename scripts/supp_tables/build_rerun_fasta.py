#!/usr/bin/env python3
"""Build the final input FASTA and the substitution table for the 48 candidates
whose sequence differs between the candidate FASTA and this work's re-annotation.

Sequence rule (decided 2026-11-09): the deposited NCBI annotation of
X. fastidiosa Temecula1 (GCF_000007245.1) is the gold standard. Candidates that
map to it take the deposited sequence; the remainder keep the candidate FASTA
sequence and are flagged as such.

Outputs (in supplementary_tables/):
  predict_rerun_input.faa      48 sequences, ready for SignalP/TargetP/etc.
  SEQ_REPLACEMENT_TABLE.tsv    audit trail of every substitution
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]          # paper_pan_effectome/
SUPP = ROOT / "xf-effectome-pangenome" / "supplementary_tables"
FASTA_421 = ROOT / "supplementary" / "Supplementary_Data_S2_Xyps_421.faa"
DEPOSITED = SUPP / "public_temecula1_48.faa"
LENGTHS = SUPP / "public_vs_s2_lengths.tsv"
CHECK = SUPP / "CHECK_length_mismatch_candidates.tsv"


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        elif line.strip():
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def read_tsv(path):
    rows = []
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    for line in lines[1:]:
        if line.strip():
            vals = line.split("\t")
            vals += [""] * (len(head) - len(vals))
            rows.append(dict(zip(head, vals)))
    return rows


def main():
    all421 = read_fasta(FASTA_421)
    # index the 421 by the candidate id, which is the first token of the header
    by_cand = {h.split()[0].split("|")[0]: s for h, s in all421.items()}

    deposited = {}          # Xyp -> (accession, sequence)
    for h, s in read_fasta(DEPOSITED).items():
        parts = h.split("|")
        deposited[parts[0]] = (parts[2] if len(parts) > 2 else "", s)

    lengths = {r["Xyp"]: r for r in read_tsv(LENGTHS)}
    check = read_tsv(CHECK)

    out_fa, rows, missing = [], [], []
    for r in check:
        xyp, pd, cand = r["Xyp_name"], r["PD"], r["candidate_id"]
        len_fasta = r["length_candidate_fasta"]
        len_unified = r["length_unified_sequence"]
        if xyp in deposited:
            acc, seq = deposited[xyp]
            source, note = "NCBI_Temecula1", ""
        else:
            seq = by_cand.get(cand, "")
            acc, source = "", "candidate_FASTA"
            note = "no Temecula1 counterpart found via old_locus_tag"
            if not seq:
                missing.append((xyp, cand))
                note = "SEQUENCE NOT FOUND in the 421 FASTA - resolve manually"
        if seq:
            out_fa.append(f">{xyp}|{pd}|{source}|{acc or 'NA'}|{len(seq)}aa\n{seq}")
        rows.append({
            "Xyp_name": xyp,
            "PD": pd,
            "candidate_id": cand,
            "seq_source": source,
            "ncbi_protein": acc,
            "len_candidate_fasta": len_fasta,
            "len_this_work_reannotation": len_unified,
            "len_final": str(len(seq)) if seq else "",
            "agrees_with": lengths.get(xyp, {}).get("deposited_agrees_with", ""),
            "note": note,
        })

    (SUPP / "predict_rerun_input.faa").write_text("\n".join(out_fa) + "\n")
    head = list(rows[0].keys())
    (SUPP / "SEQ_REPLACEMENT_TABLE.tsv").write_text(
        "\t".join(head) + "\n"
        + "\n".join("\t".join(r[h] for h in head) for r in rows) + "\n"
    )

    n_dep = sum(1 for r in rows if r["seq_source"] == "NCBI_Temecula1")
    print(f"rows in table: {len(rows)}")
    print(f"sequences written: {len(out_fa)}  (deposited {n_dep}, candidate FASTA {len(out_fa) - n_dep})")
    changed = sum(1 for r in rows
                  if r["len_final"] and r["len_final"] != r["len_candidate_fasta"])
    print(f"candidates whose sequence changes vs the candidate FASTA: {changed}")
    if missing:
        print("UNRESOLVED:", missing)
    for r in rows:
        if r["Xyp_name"] in {"Xyp1", "Xyp2", "Xyp3", "Xyp4", "Xyp5"}:
            print("  named:", r["Xyp_name"], r["seq_source"], r["ncbi_protein"],
                  f"{r['len_candidate_fasta']} -> {r['len_final']} aa")


if __name__ == "__main__":
    main()
