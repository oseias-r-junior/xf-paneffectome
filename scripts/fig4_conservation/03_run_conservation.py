#!/usr/bin/env python3
"""Conservation of the five Xyps across the species list: sequence layer (BLASTP) and, optionally,
domain layer (Pfam, Jaccard of domain sets). The structural layer is a separate step (see the end).

Queries are the Temecula1 RefSeq proteins of the five Xyps, taken by old locus tag. Mapping below comes
from the project notes; CHECK it against your own list before trusting the figure:
    Xyp1 = PD0540   Xyp2 = PD0044   Xyp3 = PD1905   Xyp4 = PD1168   Xyp5 = PD1055
Caveat for Xyp4/PD1168: the pangenome version has an N-terminal extension that the old Temecula1 protein
lacks; a query that is shorter than the real protein lowers query coverage of true homologs. Use
--min-cov 50 as a sensitivity run.

Calls per (Xyp, species), best hit by bit score:
    strong   E <= 1e-10, identity >= 50 %, query AND subject coverage >= 65 %   (the Methods thresholds)
    weak     E <= 1e-5 but below the strong thresholds   (kept so the figure has no binary cliff)
    none     no hit at E <= 1e-5
Positive controls (Xylella rows) must come out 'strong' for every Xyp; if not, something is wrong with
the query or the proteome, not with biology.

Run on CCAST, project root, env xf_snake (biopython, pandas, matplotlib); BLAST+/HMMER come from xf_prokka:
    python scripts/fig4_conservation/03_run_conservation.py --threads 8
    python scripts/fig4_conservation/03_run_conservation.py --threads 8 --pfam /path/Pfam-A.hmm   # + domains
Outputs (results/fig4/): conservation_blast.tsv, conservation_matrix.tsv, fig_conservation_5xyps.png/.svg,
and with --pfam: conservation_domains.tsv
"""
import argparse
import csv
import glob
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
XYPS = {"Xyp1": "PD0540", "Xyp2": "PD0044", "Xyp3": "PD1905", "Xyp4": "PD1168", "Xyp5": "PD1055"}
CTRL = "RpoB_ctrl"   # sensitivity control: a universally conserved protein; must be 'strong' in EVERY proteome
DEFAULT_ENV = "/mmfs1/scratch/thunder.scratch/o.rodriguesfeitosa/micromamba/envs/xf_prokka/bin"
FMT = "6 qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore"


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(map(str, cmd))}\n{p.stderr[:600]}")
    return p


def xyp_queries(out_faa):
    c = glob.glob(str(REPO / "annotation/refs_tmp/ncbi_dataset/data/GCF_000007245*/genomic.gbff"))
    if not c:
        sys.exit("Temecula1 GenBank not found (rule reference_proteins); pass a copy under annotation/refs_tmp/")
    want = {v: k for k, v in XYPS.items()}
    found = {}
    for rec in SeqIO.parse(c[0], "genbank"):
        for ft in rec.features:
            if ft.type != "CDS" or "translation" not in ft.qualifiers:
                continue
            for tag in ft.qualifiers.get("old_locus_tag", []):
                m = re.search(r"PD_?\d{4}", tag)
                if m and m.group(0).replace("_", "") in want:
                    found[want[m.group(0).replace("_", "")]] = ft.qualifiers["translation"][0]
    missing = [k for k in XYPS if k not in found]
    if missing:
        sys.exit(f"no CDS with an old_locus_tag matching: {missing} (pseudogene or renumbered in current RefSeq?)")
    # Sensitivity control: DNA-directed RNA polymerase subunit beta (exact product; beta' is a different gene).
    for rec in SeqIO.parse(c[0], "genbank"):
        for ft in rec.features:
            if ft.type == "CDS" and "translation" in ft.qualifiers and \
                    (ft.qualifiers.get("product") or [""])[0].strip() == "DNA-directed RNA polymerase subunit beta":
                found[CTRL] = ft.qualifiers["translation"][0]
    if CTRL not in found:
        print("WARNING: RpoB control not found in the Temecula1 GenBank; sensitivity control skipped")
    with open(out_faa, "w") as fh:
        for k in list(XYPS) + ([CTRL] if CTRL in found else []):
            fh.write(f">{k}\n{found[k]}\n")
    return {k: len(v) for k, v in found.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--proteomes", default=str(REPO / "data/conservation/proteomes"))
    ap.add_argument("--manifest", default=str(REPO / "data/conservation/manifest.tsv"))
    ap.add_argument("--outdir", default=str(REPO / "results/fig4"))
    ap.add_argument("--blast-bin", default=DEFAULT_ENV)
    ap.add_argument("--pfam", default=None, help="Pfam-A.hmm (hmmpress-ed); enables the domain layer")
    ap.add_argument("--min-id", type=float, default=50.0)
    ap.add_argument("--min-cov", type=float, default=65.0)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    q = out / "xyp_queries.faa"
    lens = xyp_queries(q)
    print("Queries:", {k: f"{XYPS[k]} ({lens[k]} aa)" for k in XYPS})

    man = list(csv.DictReader(open(a.manifest), delimiter="\t"))
    db_faa = out / "all_proteomes.faa"
    with open(db_faa, "w") as fh:
        for r in man:
            fh.write(open(Path(a.proteomes) / (re.sub(r"[^A-Za-z0-9]+", "_", r["species"]).strip("_") + ".faa")).read())
    run([f"{a.blast_bin}/makeblastdb", "-dbtype", "prot", "-in", str(db_faa), "-out", str(out / "allprot"), "-logfile", "/dev/null"])
    tsv = out / "blast_raw.tsv"
    run([f"{a.blast_bin}/blastp", "-query", str(q), "-db", str(out / "allprot"), "-out", str(tsv), "-outfmt", FMT,
         "-evalue", "1e-5", "-max_target_seqs", "5000", "-num_threads", str(a.threads)])

    species_of = {re.sub(r"[^A-Za-z0-9]+", "_", r["species"]).strip("_"): r for r in man}

    # METHOD CORRECTION (2026-10-29), triggered by the RpoB sensitivity control and NOT by any Xyp result:
    # the first version kept ONE HSP per query-subject pair (-max_hsps 1). Long proteins with lineage-specific
    # insertions (RpoB in Proteobacteria vs Gram-positives) align in several segments, so the single-HSP
    # coverage was too low (Clavibacter RpoB: 54 % identity but 45 % coverage). Coverage is now the UNION of
    # all HSPs of the pair, identity the alignment-length-weighted mean, bit score the sum over HSPs.
    hsps = defaultdict(list)
    for line in open(tsv):
        f = line.rstrip("\n").split("\t")
        hsps[(f[0], f[1])].append((float(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]),
                                   int(f[7]), int(f[8]), int(f[9]), float(f[10]), float(f[11])))

    def union_len(intervals):
        iv = sorted((min(x, y), max(x, y)) for x, y in intervals)
        total, cs, ce = 0, None, None
        for s_, e_ in iv:
            if ce is None or s_ > ce + 1:
                if ce is not None:
                    total += ce - cs + 1
                cs, ce = s_, e_
            else:
                ce = max(ce, e_)
        return total + (ce - cs + 1 if ce is not None else 0)

    best = {}
    for (xyp, subj), hs in hsps.items():
        ql, sl = hs[0][4], hs[0][7]
        aln = sum(h[1] for h in hs)
        h_ = {"subject": subj, "pident": sum(h[0] * h[1] for h in hs) / aln,
              "qcov": 100 * union_len([(h[2], h[3]) for h in hs]) / ql,
              "scov": 100 * union_len([(h[5], h[6]) for h in hs]) / sl,
              "evalue": min(h[8] for h in hs), "bits": sum(h[9] for h in hs)}
        key = (xyp, subj.split("|")[0])
        if key not in best or h_["bits"] > best[key]["bits"]:
            best[key] = h_

    def call(h):
        if not h:
            return "none"
        if h["evalue"] <= 1e-10 and h["pident"] >= a.min_id and h["qcov"] >= a.min_cov and h["scov"] >= a.min_cov:
            return "strong"
        return "weak"

    rows = []
    queries = list(XYPS) + ([CTRL] if CTRL in lens else [])
    for sp, r in species_of.items():
        for xyp in queries:
            h = best.get((xyp, sp))
            rows.append([xyp, XYPS.get(xyp, "ctrl"), r["species"], r["niche_category"], r.get("role", ""), call(h),
                         f"{h['pident']:.1f}" if h else "", f"{h['qcov']:.0f}" if h else "",
                         f"{h['scov']:.0f}" if h else "", f"{h['evalue']:.1e}" if h else "", h["subject"].split("|", 1)[1] if h else ""])
    with open(out / "conservation_blast.tsv", "w") as fh:
        fh.write("xyp\tpd\tspecies\tniche\trole\tcall\tpident\tqcov\tscov\tevalue\thit\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    # positive-control check, then matrix + summary per niche
    bad = [(r[0], r[2]) for r in rows if r[4] == "positive_control" and r[5] != "strong" and r[0] != CTRL]
    print("\nPositive controls (Xylella): " + ("all strong" if not bad else f"PROBLEM, not strong: {bad}"))
    ctrl_rows = [r for r in rows if r[0] == CTRL]
    if ctrl_rows:
        nb = [r[2] for r in ctrl_rows if r[5] != "strong"]
        print(f"Sensitivity control (RpoB): strong in {len(ctrl_rows) - len(nb)}/{len(ctrl_rows)} proteomes"
              + ("" if not nb else f"  <-- NOT strong in: {nb}  (proteome or method problem there; do not interpret that species)"))
    niches = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for r in rows:
        if r[4] in ("positive_control",) or r[0] == CTRL:
            continue
        niches[r[3]][r[0]][("strong", "weak", "none").index(r[5])] += 1
    print("\nSpecies with a STRONG / weak / no homolog, per niche (excluding positive controls):")
    for n, d in niches.items():
        print(f"  {n:24s}" + "  ".join(f"{x}:{d[x][0]}/{d[x][1]}/{d[x][2]}" for x in XYPS))

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        order = sorted({(r[3], r[2], r[4]) for r in rows}, key=lambda t: (t[2] != "positive_control", t[0], t[1]))
        colors = {"strong": "#264653", "weak": "#e9c46a", "none": "#f1f1f1"}
        fig, ax = plt.subplots(figsize=(6.2, 0.28 * len(order) + 1.6))
        for yi, (niche, sp, role) in enumerate(order):
            for xi, xyp in enumerate(XYPS):
                r = next(x for x in rows if x[0] == xyp and x[2] == sp)
                ax.add_patch(plt.Rectangle((xi, len(order) - yi - 1), 1, 1, fc=colors[r[5]], ec="white", lw=1.2))
                if r[6]:
                    ax.text(xi + .5, len(order) - yi - .5, r[6].split(".")[0], ha="center", va="center", fontsize=6,
                            color="white" if r[5] == "strong" else "black")
        ax.set_xlim(0, 5); ax.set_ylim(0, len(order))
        ax.set_xticks([i + .5 for i in range(5)]); ax.set_xticklabels([f"{k}\n{v}" for k, v in XYPS.items()], fontsize=7)
        ax.set_yticks([len(order) - i - .5 for i in range(len(order))])
        en = {"patogenos_de_plantas": "plant pathogen", "simbiontes_de_plantas": "plant symbiont",
              "endofitos_de_plantas": "plant endophyte", "bacterias_de_solo": "soil", "patogenos_humanos": "human pathogen",
              "bacterias_de_inseto": "insect-associated", "UNCATEGORIZED": "other", "sister_species_control": "sister species"}
        ax.set_yticklabels([f"{sp}  [{en.get(niche, niche)}]" for niche, sp, role in order], fontsize=6)
        ax.xaxis.tick_top(); ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title("Conservation of the five Xyps (BLASTP; number = % identity)\ndark: strong homolog, yellow: weak, light: none", fontsize=8, pad=26)
        fig.tight_layout()
        for ext in ("png", "svg"):
            fig.savefig(out / f"fig_conservation_5xyps.{ext}", dpi=300)
        print(f"\nFigure -> {out}/fig_conservation_5xyps.png")
    except ImportError:
        print("(matplotlib missing: figure skipped)")

    if a.pfam:
        # Domain layer now covers STRONG and WEAK hits: for strong hits a shared domain is almost tautological,
        # the information is in the weak (remote) ones.
        hits_faa = out / "hits_for_pfam.faa"
        wanted = {(r[0], r[10]): (r[2], r[5]) for r in rows if r[5] in ("strong", "weak") and r[10]}
        by_key = defaultdict(list)
        for (xyp_, key_) in wanted:
            by_key[key_].append(xyp_)
        n = 0
        with open(hits_faa, "w") as fh:
            for rec in SeqIO.parse(db_faa, "fasta"):
                key = rec.id.split("|", 1)[1]
                for xyp_ in by_key.get(key, []):
                    fh.write(f">{xyp_}__{rec.id}\n{rec.seq}\n")
                    n += 1

        def domains(faa, outfile):
            run([f"{a.blast_bin}/hmmscan", "--cut_ga", "--domtblout", str(outfile), "--noali", "-o", "/dev/null", a.pfam, str(faa)])
            d = defaultdict(set)
            for line in open(outfile):
                if not line.startswith("#"):
                    f = line.split()
                    d[f[3]].add(f[0])
            return d

        dq, dh = domains(q, out / "pfam_xyps.domtbl"), domains(hits_faa, out / "pfam_hits.domtbl")
        with open(out / "conservation_domains.tsv", "w") as fh:
            fh.write("xyp\thit\tspecies\tcall\txyp_domains\thit_domains\tjaccard\n")
            for (xyp, key), (sp, cl) in wanted.items():
                hit_d = next((v for k, v in dh.items() if k.endswith("|" + key) and k.startswith(xyp + "__")), set())
                x = dq.get(xyp, set())
                j = f"{len(x & hit_d) / len(x | hit_d):.2f}" if (x | hit_d) else "NA"   # NA: neither has a Pfam domain
                fh.write(f"{xyp}\t{key}\t{sp}\t{cl}\t{','.join(sorted(x))}\t{','.join(sorted(hit_d))}\t{j}\n")
        print(f"Domain layer -> {out}/conservation_domains.tsv ({n} strong+weak hits scanned)")
    else:
        print("\nDomain layer skipped (no --pfam).")
    print("Structural layer: not run here; see the note in the answer (needs structures for the hits).")


if __name__ == "__main__":
    main()
