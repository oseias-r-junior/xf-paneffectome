#!/usr/bin/env python3
"""Map the effector candidates (XNP_pipeline.xlsx, sheet SB_hypothetical) onto the Temecula1 and 9a5c
reference proteomes by SEQUENCE, so every candidate gets a traceable PD#### / XF#### identity.

Why sequence and not names: most of the ~421 candidates carry Prokka IDs from another strain
(GCF_..._nnnnn) and have no PD#### in the sheet. The public secretome/transcriptome studies are keyed
on Temecula1 (PD) or 9a5c (XF) locus tags, so the bridge has to be homology.

What it does
  1. Builds the Temecula1 + 9a5c protein FASTA from the NCBI GenBank files (CDS translations, with
     locus_tag, old_locus_tag PD####/XF####, protein_id and product).
  2. BLASTP candidates -> references and references -> candidates (reciprocal best hit).
  3. Assigns a tier per candidate and reference:
        A  reciprocal best hit, identity >= 90 %, query AND subject coverage >= 90 %
        B  best hit with identity >= 70 % and both coverages >= 70 %
        -  no acceptable hit  (the gene has no counterpart in that reference)
  4. Validation ("prova real"): for candidates whose sheet entry already has a PD####, checks that
     the BLAST best hit in Temecula1 is that same PD####, and lists any disagreement.
  5. Optionally bridges 9a5c -> Temecula1 through gene_dictionary.csv when only 9a5c matches.

Run on CCAST from the project root (BLAST+ comes from the xf_prokka environment):
    cd /mmfs1/thunder/scratch/o.rodriguesfeitosa/xf_pangenome_2026
    micromamba activate xf_snake          # needs biopython + openpyxl
    python scripts/fig2_secretome_transcriptome/03_map_candidates_to_references.py --threads 8

Outputs (qc/fig2/):
    candidates_to_references.tsv   one row per candidate (the table the Figure 2B scripts read)
    references.faa / candidates.faa / blast_*.tsv   intermediates kept for provenance
"""
import argparse
import csv
import glob
import os
import re
import subprocess
import sys
from collections import defaultdict

import openpyxl
from Bio import SeqIO

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_ENV = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin"
PD_RE = re.compile(r"PD_?\d{4}")
XF_RE = re.compile(r"XF_?\d{4}")
OUTFMT = "6 qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore"


def norm_old(tags, rx):
    """First PD#### / XF#### among the old_locus_tag values (PD_1497 and PD1497 both appear)."""
    for t in tags:
        m = rx.search(t)
        if m:
            return m.group(0).replace("_", "")
    return ""


def build_references(gbffs, faa_out):
    """Write references.faa and return {ref_id: metadata}."""
    meta = {}
    pseudo = set()   # old locus tags that are PSEUDOGENES in the current RefSeq (no translation, so
                     # absent from the reference proteome even though the PD#### still exists)
    with open(faa_out, "w") as fh:
        for label, path in gbffs:
            n = 0
            for rec in SeqIO.parse(path, "genbank"):
                for ft in rec.features:
                    if ft.type == "gene" and ("pseudo" in ft.qualifiers or "pseudogene" in ft.qualifiers):
                        pseudo.add(norm_old(ft.qualifiers.get("old_locus_tag", []), PD_RE if label == "Tem" else XF_RE))
                    if ft.type != "CDS" or "translation" not in ft.qualifiers:
                        continue
                    q = ft.qualifiers
                    locus = (q.get("locus_tag") or ["NA"])[0]
                    old = q.get("old_locus_tag", [])
                    rx = PD_RE if label == "Tem" else XF_RE
                    rid = f"{label}|{locus}"
                    meta[rid] = {
                        "strain": label,
                        "locus_tag": locus,
                        "old_locus": norm_old(old, rx),
                        "protein_id": (q.get("protein_id") or [""])[0],
                        "product": (q.get("product") or [""])[0],
                        "aa": len(q["translation"][0]),
                    }
                    fh.write(f">{rid}\n{q['translation'][0]}\n")
                    n += 1
            print(f"  {label}: {n} CDS from {os.path.basename(os.path.dirname(path))}")
    pseudo.discard("")
    return meta, pseudo


def read_candidates(xlsx, sheet):
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    if sheet not in wb.sheetnames:
        sys.exit(f"sheet '{sheet}' not in {xlsx}; sheets: {wb.sheetnames}")
    ws = wb[sheet]
    rows = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(rows)]
    ix = {h: i for i, h in enumerate(header)}
    for need in ("gene_name", "unified_annotation"):
        if need not in ix:
            sys.exit(f"column '{need}' missing in sheet; columns: {header}")
    seq_col = "unified_aa_seq" if "unified_aa_seq" in ix else "aa_seq"
    cands = []
    for r in rows:
        gid = r[ix["gene_name"]]
        seq = r[ix[seq_col]] or r[ix["aa_seq"]] if "aa_seq" in ix else r[ix[seq_col]]
        if not gid or not seq:
            continue
        ann = str(r[ix["unified_annotation"]] or "")
        cands.append({
            "id": str(gid).strip(),
            "annotation": ann,
            "sheet_pd": (PD_RE.search(ann).group(0).replace("_", "") if PD_RE.search(ann) else ""),
            "group": str(r[ix["pangenome_group_gene"]] or "") if "pangenome_group_gene" in ix else "",
            "seq": str(seq).strip().replace("*", ""),
        })
    return cands, seq_col


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{r.stderr}")


def blast(blastbin, query, db_fasta, out, threads, workdir):
    db = os.path.join(workdir, os.path.basename(db_fasta) + ".db")
    run([os.path.join(blastbin, "makeblastdb"), "-dbtype", "prot", "-in", db_fasta, "-out", db, "-logfile", os.devnull])
    run([os.path.join(blastbin, "blastp"), "-query", query, "-db", db, "-out", out, "-outfmt", OUTFMT,
         # 25 targets, not 5: in large paralog families (hemagglutinins, XadA) the Temecula1 and 9a5c
         # orthologs could otherwise be pushed out of the top hits by paralogs of one strain.
         "-evalue", "1e-5", "-max_target_seqs", "25", "-max_hsps", "1", "-num_threads", str(threads)])


def best_hits(path):
    """{query: dict(best hit)} by bitscore, with coverages from the single HSP."""
    best = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, s = f[0], f[1]
            pid, qs, qe, ql, ss, se, sl, bits = float(f[2]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[8]), int(f[9]), float(f[11])
            h = {"subject": s, "pident": pid, "qcov": 100 * (qe - qs + 1) / ql,
                 "scov": 100 * (abs(se - ss) + 1) / sl, "bits": bits}
            if q not in best or bits > best[q]["bits"]:
                best[q] = h
    return best


def tier(h, rbh):
    if not h:
        return "-"
    if rbh and h["pident"] >= 90 and h["qcov"] >= 90 and h["scov"] >= 90:
        return "A"
    if h["pident"] >= 70 and h["qcov"] >= 70 and h["scov"] >= 70:
        return "B"
    # C = very similar but only partly covered (typically a different start site, e.g. an N-terminal
    # extension in the candidate). Flagged for review, NOT used for best_pd. PD0540 (Xyp1) is this
    # case: 94 % identity, 68 % query coverage against 9a5c.
    if h["pident"] >= 90 and h["qcov"] >= 50 and h["scov"] >= 50:
        return "C"
    return "-"


def load_dictionary(path):
    """9a5c old XF#### -> Temecula old PD#### from gene_dictionary.csv (tab-delimited despite the name)."""
    if not path or not os.path.exists(path):
        return {}
    out = {}
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            xf = norm_old(re.split(r"\s+", r.get("9a5c_old_locus_tags", "")), XF_RE)
            pd = norm_old(re.split(r"\s+", r.get("Temecula1_old_locus_tags", "")), PD_RE)
            if xf and pd:
                out[xf] = pd
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", default=os.path.join(REPO, "data/XNP_pipeline.xlsx"))
    ap.add_argument("--sheet", default="SB_hypothetical")
    ap.add_argument("--gbff-tem", default=None, help="Temecula1 GenBank (default: NCBI download of rule reference_proteins)")
    ap.add_argument("--gbff-9a5c", default=None, help="9a5c GenBank (default: same source)")
    ap.add_argument("--dictionary", default=os.path.join(REPO, "data/gene_dictionary.csv"))
    ap.add_argument("--blast-bin", default=DEFAULT_ENV)
    ap.add_argument("--outdir", default=os.path.join(REPO, "qc/fig2"))
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    def find(acc, given):
        if given:
            return given
        c = glob.glob(os.path.join(REPO, f"annotation/refs_tmp/ncbi_dataset/data/{acc}*/genomic.gbff"))
        if not c:
            sys.exit(f"GenBank for {acc} not found; run rule reference_proteins or pass --gbff-*")
        return c[0]

    os.makedirs(a.outdir, exist_ok=True)
    print("Building reference proteomes ...")
    refs_faa = os.path.join(a.outdir, "references.faa")
    meta, pseudo = build_references([("Tem", find("GCF_000007245", a.gbff_tem)), ("9a5", find("GCF_000006725", a.gbff_9a5c))], refs_faa)

    tem_old = {m["old_locus"] for m in meta.values() if m["strain"] == "Tem" and m["old_locus"]}
    print("Reading candidates ...")
    cands, seq_col = read_candidates(a.xlsx, a.sheet)
    print(f"  {len(cands)} candidates from sheet '{a.sheet}' (sequence column: {seq_col})")
    cand_faa = os.path.join(a.outdir, "candidates.faa")
    with open(cand_faa, "w") as fh:
        for c in cands:
            fh.write(f">{c['id']}\n{c['seq']}\n")

    print("BLASTP candidates -> references and back ...")
    f_out, r_out = os.path.join(a.outdir, "blast_cand_vs_ref.tsv"), os.path.join(a.outdir, "blast_ref_vs_cand.tsv")
    blast(a.blast_bin, cand_faa, refs_faa, f_out, a.threads, a.outdir)
    blast(a.blast_bin, refs_faa, cand_faa, r_out, a.threads, a.outdir)

    # Forward hits per candidate AND per reference strain; reverse best hit per reference protein.
    fwd = defaultdict(dict)
    with open(f_out) as fh:
        raw = defaultdict(list)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            raw[(f[0], f[1].split("|")[0])].append(f)
    for (q, strain), lines in raw.items():
        best = max(lines, key=lambda f: float(f[11]))
        qs, qe, ql, ss, se, sl = int(best[4]), int(best[5]), int(best[6]), int(best[7]), int(best[8]), int(best[9])
        fwd[q][strain] = {"subject": best[1], "pident": float(best[2]),
                          "qcov": 100 * (qe - qs + 1) / ql, "scov": 100 * (abs(se - ss) + 1) / sl}
    rev = best_hits(r_out)
    xf2pd = load_dictionary(a.dictionary)
    if not xf2pd:
        print("  (no gene_dictionary.csv found: 9a5c->Temecula1 bridge skipped)")

    cols = ["candidate", "annotation", "sheet_pd", "roary_group"]
    for s, name in (("Tem", "tem"), ("9a5", "9a5c")):
        cols += [f"{name}_locus", f"{name}_old", f"{name}_product", f"{name}_pident", f"{name}_qcov", f"{name}_scov", f"{name}_rbh", f"{name}_tier"]
    cols += ["sheet_pd_status", "best_pd", "best_pd_source", "pd_check"]

    rows, tiers, agree, disagree = [], defaultdict(int), 0, []
    for c in cands:
        row = [c["id"], c["annotation"], c["sheet_pd"], c["group"]]
        info = {}
        for s, name in (("Tem", "tem"), ("9a5", "9a5c")):
            h = fwd[c["id"]].get(s)
            rbh = bool(h) and rev.get(h["subject"], {}).get("subject") == c["id"]
            t = tier(h, rbh)
            m = meta.get(h["subject"], {}) if h else {}
            info[name] = (t, m)
            tiers[(name, t)] += 1
            row += [m.get("locus_tag", ""), m.get("old_locus", ""), m.get("product", ""),
                    f"{h['pident']:.1f}" if h else "", f"{h['qcov']:.0f}" if h else "", f"{h['scov']:.0f}" if h else "",
                    "yes" if rbh else "no", t]
        # consolidated PD identity: sheet > Temecula1 hit > 9a5c hit bridged through the dictionary
        t_tem, m_tem = info["tem"]
        t_9a, m_9a = info["9a5c"]
        if c["sheet_pd"]:
            best, src = c["sheet_pd"], "sheet"
        elif t_tem != "-" and m_tem.get("old_locus"):
            best, src = m_tem["old_locus"], "blast_Temecula1"
        elif t_9a != "-" and xf2pd.get(m_9a.get("old_locus", "")):
            best, src = xf2pd[m_9a["old_locus"]], "blast_9a5c+dictionary"
        else:
            best, src = "", "none"
        check = ""
        if c["sheet_pd"] and t_tem in ("A", "B"):
            if m_tem.get("old_locus") == c["sheet_pd"]:
                check, agree = "agree", agree + 1
            elif not m_tem.get("old_locus"):
                check = "hit_has_no_old_locus_tag"      # a PD_RS gene added after 2003: cannot be compared by PD####
            else:
                check = f"DISAGREE(blast={m_tem.get('old_locus')})"
                disagree.append((c["id"], c["sheet_pd"], m_tem.get("old_locus")))
        elif c["sheet_pd"] and t_tem == "C":
            check = "partial_hit_C(review)"
        elif c["sheet_pd"]:
            check = "sheet_pd_but_no_blast_hit"
        # Why can a candidate with a PD#### in the sheet have no BLAST hit? Most likely the gene is a
        # pseudogene in today's RefSeq (or the sequence differs at the N-terminus).
        # Three-way and EXPLICIT: an earlier version labelled everything that was not a pseudogene as
        # "has CDS", which hid IDs that no longer exist in the current annotation at all.
        status = ""
        if c["sheet_pd"]:
            if c["sheet_pd"] in pseudo:
                status = "pseudogene_in_current_RefSeq"
            elif c["sheet_pd"] in tem_old:
                status = "has_CDS_in_current_RefSeq"
            else:
                status = "PD_id_absent_from_current_RefSeq"   # re-annotated / merged / old_locus_tag dropped
        row += [status, best, src, check]
        rows.append(row)

    out = os.path.join(a.outdir, "candidates_to_references.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        w.writerows(rows)

    n = len(cands)
    print(f"\nCandidates: {n}")
    for name in ("tem", "9a5c"):
        print(f"  vs {name:5s}: tier A={tiers[(name, 'A')]:4d}  B={tiers[(name, 'B')]:4d}  "
              f"C(partial cov., review)={tiers[(name, 'C')]:4d}  no match={tiers[(name, '-')]:4d}")
    stat = defaultdict(int)
    for r in rows:
        if r[-4]:
            stat[r[-4]] += 1
    print("  candidates with a PD#### in the sheet, by RefSeq status:", dict(stat))
    have = sum(1 for r in rows if r[-2] != "none")
    print(f"  with a usable PD#### identity: {have} / {n}   (without: {n - have} = no counterpart in Temecula1/9a5c)")
    src = defaultdict(int)
    for r in rows:
        src[r[-2]] += 1
    print("  PD#### source:", dict(src))
    print(f"\nValidation on candidates that already had a PD#### in the sheet: {agree} agree, {len(disagree)} disagree")
    for d in disagree[:15]:
        print(f"  DISAGREE {d[0]}: sheet={d[1]} blast={d[2]}")
    print(f"\nTable: {out}")


if __name__ == "__main__":
    main()
