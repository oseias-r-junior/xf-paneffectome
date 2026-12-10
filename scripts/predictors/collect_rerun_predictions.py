#!/usr/bin/env python3
"""Merge the predictor outputs for the 48 re-run sequences into one TSV, and report
what is still missing.

Incremental: run it after each submission. It parses the real output formats of the
seven predictors as they are actually produced (web pages included), keys every row on
the FASTA header, and never invents a value it could not read.

    python3 collect_rerun_predictions.py

One header in the input FASTA carries no identifier (`||candidate_FASTA|NA|84aa`): it is
candidate GCF_000219235_00064, one of the 332 candidates with no Temecula1 counterpart
and therefore no Xyp name. It is resolved by position and reported under that id.
"""
import argparse
import datetime
import html
import json
import os
import re
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FAA = os.path.join(ROOT, "supplementary_tables", "predict_rerun_input.faa")
OUT = os.path.join(ROOT, "data", "rerun_predictions")
MERGED = os.path.join(OUT, "rerun_predictions_merged.tsv")

NAMELESS = "||candidate_FASTA|NA|84aa"
NAMELESS_ID = "GCF_000219235_00064"

TOOLS = ["SignalP 6.0", "SecretomeP 2.0", "DeepTMHMM", "TargetP 2.0",
         "WoLF PSORT", "NLStradamus", "NucPred"]


def read_fasta_ids():
    ids = []
    with open(FAA) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].strip())
    return ids


def first_existing(*paths):
    for p in paths:
        if os.path.isfile(p) and os.path.getsize(p):
            return p
    return None


def key(header):
    """Normalise a header to a comparison key.

    The predictors mangle headers differently: DTU replaces '|' and '.' with '_',
    WoLF PSORT keeps them. Strip every non-alphanumeric character and lowercase.
    """
    return re.sub(r"[^A-Za-z0-9]", "", header).lower()


def strip_tags(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        txt = fh.read()
    txt = re.sub(r"(?is)<(script|style).*?</\1>", " ", txt)
    txt = re.sub(r"(?i)<br\s*/?>", "\n", txt)
    txt = re.sub(r"(?i)</(tr|p|div|pre|li)>", "\n", txt)
    txt = re.sub(r"<[^>]+>", " ", txt)
    return html.unescape(txt)


# ----------------------------------------------------------------- parsers
def parse_signalp(path):
    """SignalP 6.0 prediction_results.txt.

    Columns: ID, Prediction, OTHER, SP(Sec/SPI), LIPO(Sec/SPII), TAT(Tat/SPI),
    TATLIPO(Tat/SPII), PILIN(Sec/SPIII), CS Position.
    Reported in the style the original workbook used: the CS string, or NO_SP.
    """
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            cs = f[-1].strip()
            pred = f[1].strip()
            if pred == "OTHER":
                out[key(f[0])] = "NO_SP"
            else:
                # the class matters now: SP is Sec/SPI, LIPO is a Sec/SPII lipoprotein
                out[key(f[0])] = ("%s, %s" % (pred, cs)) if cs else pred
    return out


def parse_secretomep(path):
    """SecretomeP 2.0 result page: Network 1/2/3, SecP score, Sequence name."""
    out = {}
    for line in strip_tags(path).splitlines():
        f = line.split()
        if len(f) >= 5 and re.fullmatch(r"0\.\d+|1\.0+", f[0]):
            try:
                float(f[3])
            except ValueError:
                continue
            out[key(f[4])] = f[3]
    return out


def parse_deeptmhmm(path):
    """predicted_topologies.3line: header, sequence, topology string.

    DeepTMHMM appends its class to the header as ' | GLOB', ' | TM' or ' | SP',
    which has to come off before the header can be matched.
    """
    out = {}
    with open(path, encoding="utf-8") as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    for i in range(0, len(lines) - 2, 3):
        head = lines[i].lstrip(">")
        cls = ""
        m = re.search(r"\s\|\s(GLOB|TM|SP|SP\+TM|BETA)\s*$", head)
        if m:
            cls, head = m.group(1), head[:m.start()]
        n_tm = len(re.findall(r"M+", lines[i + 2]))
        out[key(head)] = "%s, %d TM" % (cls or "?", n_tm)
    return out


def parse_targetp_zip(path):
    """TargetP 2.0 'all results' archive.

    The archive holds only per-sequence files and no summary table, so the call is
    recovered from each `*_pred.txt`: its column header names the predicted class
    (`# pos  aa  <CLASS> CS`), and the cleavage site is the position where the CS
    column peaks.
    """
    out = {}
    with zipfile.ZipFile(path) as z:
        for n in z.namelist():
            if not n.endswith("_pred.txt"):
                continue
            name, cls, best, best_pos = None, None, 0.0, None
            for line in z.read(n).decode("utf-8", "replace").splitlines():
                if line.startswith("# Name="):
                    name = line.split("=", 1)[1].strip()
                elif line.startswith("# pos"):
                    # '# pos  aa  <CLASS> CS'  ->  ['pos', 'aa', '<CLASS>', 'CS']
                    cols = line.lstrip("#").replace("\t", " ").split()
                    cls = cols[2] if len(cols) > 3 else None
                elif line.strip() and not line.startswith("#"):
                    f = line.split()
                    if len(f) >= 3:
                        try:
                            v = float(f[2])
                        except ValueError:
                            continue
                        if v > best:
                            best, best_pos = v, int(f[0])
            if name and cls:
                if cls == "OTHER":
                    out[key(name)] = "noTP"
                else:
                    out[key(name)] = ("%s (CS pos: %s-%s. Pr: %.4f)"
                                      % (cls, best_pos, best_pos + 1, best)
                                      if best_pos else cls)
    return out


def parse_wolfpsort(path):
    """WoLF PSORT result page: '<name> details <comp>: <k>, <comp>: <k>, ...'."""
    out = {}
    txt = strip_tags(path) if path.endswith((".html", ".htm")) else open(path).read()
    for m in re.finditer(r"(\S+)\s+details\s+([A-Za-z._]+:\s*[\d.]+(?:\s*,\s*[A-Za-z._]+:\s*[\d.]+)*)",
                         txt):
        name, votes = m.group(1), m.group(2)
        top = votes.split(",")[0].strip()
        out[key(name)] = "%s | %s" % (top, re.sub(r"\s+", " ", votes))
    return out


def parse_nlstradamus(path):
    """NLStradamus tabular output.

    Columns: ID, algorithm, score, start, stop, sequence. Only sequences WITH a hit
    appear, so every sequence in the input is first set to 'no NLS >= 0.6' and the hits
    then overwrite it. Without that, a sequence with no NLS would be indistinguishable
    from one the predictor never saw.
    """
    out = {key(i): "no NLS >= 0.6" for i in read_fasta_ids()}
    hits = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6:
                hits.setdefault(key(f[0]), []).append(
                    "%s-%s %s (posterior %s)" % (f[3], f[4], f[5], f[2]))
    for k, v in hits.items():
        out[k] = "; ".join(v)
    return out


def parse_nucpred(path):
    """NucPred batch output: '<name>  <score>'."""
    out = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2 and re.fullmatch(r"[01]\.\d+", f[-1]):
                out[key(" ".join(f[:-1]))] = f[-1]
    return out


SOURCES = [
    ("SignalP 6.0", parse_signalp,
     (os.path.join(OUT, "signalp6", "biolib_results", "prediction_results.txt"),
      os.path.join(OUT, "signalp6", "prediction_results.txt"))),
    ("SecretomeP 2.0", parse_secretomep,
     (os.path.join(OUT, "secretomep2", "secretomep2_gramneg.html"),
      os.path.join(OUT, "secretomep2", "secretomep2_gramneg.txt"))),
    ("DeepTMHMM", parse_deeptmhmm,
     (os.path.join(OUT, "predicted_topologies.3line"),
      os.path.join(OUT, "biolib_results", "predicted_topologies.3line"))),
    ("TargetP 2.0", parse_targetp_zip,
     (os.path.join(ROOT, "results", "rerun", "output_all_results.zip"),
      os.path.join(OUT, "targetp2", "output_all_results.zip"))),
    ("WoLF PSORT", parse_wolfpsort,
     (os.path.join(OUT, "wolfpsort", "wolfpsort_plant.html"),
      os.path.join(OUT, "wolfpsort", "wolfpsort_plant.txt"))),
    ("NLStradamus", parse_nlstradamus,
     (os.path.join(OUT, "nlstradamus", "nlstradamus_posterior_0.6.tsv"),)),
    ("NucPred", parse_nucpred,
     (os.path.join(OUT, "nucpred", "nucpred_scores.txt"),)),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--date", default=datetime.date.today().isoformat())
    args = ap.parse_args()

    ids = read_fasta_ids()
    cols, found, missing = {}, [], []

    for name, parser, paths in SOURCES:
        p = first_existing(*paths)
        if not p:
            missing.append(name)
            continue
        try:
            cols[name] = parser(p)
        except Exception as exc:
            print("  ! %-15s unparsable (%s): %s" % (name, os.path.basename(p), exc),
                  file=sys.stderr)
            missing.append(name)
            continue
        found.append((name, p, cols[name]))

    with open(MERGED, "w", encoding="utf-8") as fh:
        fh.write("\t".join(["candidate"] + [n for n, _, _ in found]) + "\n")
        for i in ids:
            label = "%s%s" % (NAMELESS_ID, i) if i == NAMELESS else i
            k = key(i)
            fh.write("\t".join([label] + [d.get(k, "") for _, _, d in found]) + "\n")

    print("%d sequences, %d of %d predictors present\n" % (len(ids), len(found), len(TOOLS)))
    keys = [key(i) for i in ids]
    for name, p, d in found:
        hit = sum(1 for k in keys if k in d)
        flag = "" if hit == len(ids) else "   <-- %d of %d matched" % (hit, len(ids))
        print("  ok      %-15s %s%s" % (name, os.path.relpath(p, ROOT), flag))
    for name in missing:
        print("  MISSING %-15s" % name)

    print("\nmerged -> %s" % os.path.relpath(MERGED, ROOT))
    if missing:
        print("\nStill to run: %s" % ", ".join(missing))
    else:
        print("\nAll seven present. Next: rebuild S2 and S7, and reissue Data S2.")
    print("Record the access date (%s) and the parameter used in "
          "data/rerun_predictions/ACCESS_DATES.txt." % args.date)


if __name__ == "__main__":
    main()
