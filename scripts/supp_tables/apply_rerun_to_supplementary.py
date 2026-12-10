"""Carry the re-run predictions into the supplementary workbook.

DESIGN DECISION, which the Methods text already commits us to.

Paragraph 72 of the draft says that where the deposited Temecula1 sequence differs from the
sequence that was current when the filters were applied, "the deposited sequence is the one
reported and used for downstream prediction, while the composition of the candidate set
reflects the filters as they were applied", and that for Xyp5 "both predictions are reported in
Supplementary Table S2".

So the re-run values are NOT written over the 2023 values. Overwriting would destroy the record
of the funnel as it was actually applied -- and would make S3a (the funnel counts), S7 (the
prioritization built on those counts) and the Results text inconsistent with S2, because a
candidate that no longer passes a criterion would still be in the table with no explanation.
Instead:

  * S2_Xyps keeps every 2023 value untouched. It is the funnel as applied.
  * A new sheet, S2_rerun_predictions, carries the deposited-sequence predictions for the 48
    sequences that changed, next to what the 2023 round said, with the differences named.
  * S7 keeps its ranking, and gains a column that names the candidates whose underlying
    predictions changed, so a reader can see at once whether a rank rests on a call that has
    since moved.
  * Data S2 is reissued: the 48 changed sequences are replaced by the final ones.

Everything else is bookkeeping: the TMHMM -> DeepTMHMM rename, the sheet renamed off "pending",
the 40 kDa flag, the declared NucPred threshold, and the index brought up to date.

Run:  python apply_rerun_to_supplementary.py
"""
from __future__ import annotations

import re
import shutil
from datetime import date
from pathlib import Path

from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font

ROOT = Path(r"C:\Users\oseia\OneDrive\Documents\02_academic\publications\drafts"
            r"\paper_pan_effectome")
PKG = ROOT / "Para_Adrian_e_Tom_2026-11-21"
WB_PATH = PKG / "Supplementary_Tables_v5.xlsx"
MERGED = ROOT / "xf-effectome-pangenome/data/rerun_predictions/rerun_predictions_merged.tsv"
NOD = ROOT / "xf-effectome-pangenome/data/rerun_predictions/nod/nod_nols_48.tsv"
FAA = ROOT / "xf-effectome-pangenome/supplementary_tables/predict_rerun_input.faa"

TODAY = date.today().isoformat()
NUCPRED_CUT = 0.80

HDR_FONT = Font(bold=True)


# --------------------------------------------------------------------------- inputs
def read_merged() -> dict[str, dict[str, str]]:
    lines = MERGED.read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split("\t")
    out = {}
    for ln in lines[1:]:
        if not ln.strip():
            continue
        f = ln.split("\t")
        rec = dict(zip(hdr, f))
        out[rec["candidate"]] = rec
    return out


def read_nod() -> dict[str, str]:
    out = {}
    for ln in NOD.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) >= 4:
            # 0-based start/end, as the clinod MEDIUM_TAB output writes them
            out[f[0]] = "NoLS %d-%d %s" % (int(f[1]) + 1, int(f[2]) + 1, f[3])
        else:
            out[f[0]] = "no NoLS"
    return out


def read_faa() -> dict[str, str]:
    out, name, buf = {}, None, []
    for ln in FAA.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name, buf = ln[1:].strip(), []
        elif ln.strip():
            buf.append(ln.strip())
    if name:
        out[name] = "".join(buf)
    return out


def parse_key(key: str) -> dict[str, str]:
    """'Xyp5|PD1055|NCBI_Temecula1|WP_027700741.1|173aa' -> fields."""
    f = key.split("|")
    f += [""] * (5 - len(f))
    return {"xyp": f[0], "pd": f[1], "seq_source": f[2],
            "ncbi": "" if f[3] == "NA" else f[3],
            "length": int(f[4].replace("aa", "")) if f[4] else 0}


# --------------------------------------------------------------- what actually changed
def describe_change(old: dict, new: dict) -> str:
    """Name the differences between the 2023 row and the deposited-sequence prediction."""
    notes = []

    o_sp, n_sp = str(old["SignalP"] or ""), new["SignalP 6.0"]
    o_has = o_sp.startswith("CS pos")
    n_has = n_sp != "NO_SP"
    n_class = n_sp.split(",")[0] if n_has else ""
    if not o_has and n_has:
        notes.append("signal peptide now predicted (%s)" % n_class)
    elif o_has and not n_has:
        notes.append("signal peptide no longer predicted")
    elif o_has and n_has and n_class == "LIPO":
        notes.append("signal peptide now called a lipoprotein signal peptide (Sec/SPII)")

    o_tp = str(old["compartment"] or "").strip()
    n_tp = new["TargetP 2.0"]
    if o_tp == "cTP" and not n_tp.startswith("cTP"):
        notes.append("chloroplast transit peptide no longer predicted")
    elif o_tp != "cTP" and n_tp.startswith("cTP"):
        notes.append("chloroplast transit peptide now predicted")

    o_nls = (str(old["NLStradamus"] or "0").strip() not in ("0", "", "None")
             or str(old["NucPred"] or "0").strip() not in ("0", "", "None"))
    n_nls = (not new["NLStradamus"].startswith("no NLS")
             or _nucpred_positive(new["NucPred"]))
    if o_nls and not n_nls:
        notes.append("NLS no longer predicted")
    elif n_nls and not o_nls:
        notes.append("NLS now predicted")

    return "; ".join(notes)


def _nucpred_positive(v: str) -> bool:
    try:
        return float(v) >= NUCPRED_CUT
    except (TypeError, ValueError):
        return False


# --------------------------------------------------------------------------- main
def main() -> None:
    merged = read_merged()
    nod = read_nod()
    seqs = read_faa()
    assert len(merged) == 48, len(merged)
    assert len(seqs) == 48, len(seqs)

    backup = WB_PATH.with_suffix(".xlsx.bak_%s" % TODAY)
    if not backup.exists():
        shutil.copy2(WB_PATH, backup)
        print("backup -> %s" % backup.name)

    wb = load_workbook(WB_PATH)

    # ---------------------------------------------------------------- S2_Xyps
    ws = wb["S2_Xyps"]
    hdr = [c.value for c in ws[1]]
    assert hdr[hdr.index("TMHMM")] == "TMHMM"
    ws.cell(row=1, column=hdr.index("TMHMM") + 1).value = "DeepTMHMM"
    print("S2_Xyps: TMHMM -> DeepTMHMM")

    # index the 48 by (Xyp_name or candidate_id)
    by_xyp, by_cand = {}, {}
    for key, rec in merged.items():
        p = parse_key(key)
        if p["xyp"]:
            by_xyp[p["xyp"]] = (key, rec, p)
        else:
            by_cand[key.split("|")[0]] = (key, rec, p)
    # the nameless candidate is written with its candidate_id in the merged file
    for k in list(by_xyp):
        if k.startswith("GCF_"):
            by_cand[k] = by_xyp.pop(k)

    c_name = hdr.index("Xyp_name")
    c_cand = hdr.index("candidate_id")
    c_mw = hdr.index("mw_kDa")
    col_rerun = ws.max_column + 1
    col_size = ws.max_column + 2
    ws.cell(row=1, column=col_rerun, value="sequence_rerun").font = HDR_FONT
    ws.cell(row=1, column=col_size, value="size_criterion").font = HDR_FONT

    old_rows: dict[str, dict] = {}
    n_flag = 0
    for r in range(2, ws.max_row + 1):
        name = ws.cell(row=r, column=c_name + 1).value
        cand = ws.cell(row=r, column=c_cand + 1).value
        hit = by_xyp.get(name) or by_cand.get(cand)
        if hit:
            key, rec, p = hit
            old_rows[key] = {h: ws.cell(row=r, column=i + 1).value
                             for i, h in enumerate(hdr)}
            ws.cell(row=r, column=col_rerun,
                    value="yes - see S2_rerun_predictions")
            n_flag += 1
        mw = ws.cell(row=r, column=c_mw + 1).value
        if name in ("Xyp29", "Xyp49"):
            ws.cell(row=r, column=col_size, value=(
                "exceeds the 40 kDa limit of criterion (iv) on the longer of the available "
                "sequences; retained, see Methods and S2_recomputed_MW_pI"))
    print("S2_Xyps: %d of 48 rows flagged, 2 size notes" % n_flag)
    assert n_flag == 48, "not every re-run candidate was matched in S2_Xyps: %d" % n_flag

    # --------------------------------------------------- S2_sequence_rule_pending rename
    if "S2_sequence_rule_pending" in wb.sheetnames:
        wb["S2_sequence_rule_pending"].title = "S2_sequence_rule"
        print("sheet renamed: S2_sequence_rule_pending -> S2_sequence_rule")

    # ---------------------------------------------------------- S2_rerun_predictions
    if "S2_rerun_predictions" in wb.sheetnames:
        del wb["S2_rerun_predictions"]
    pos = wb.sheetnames.index("S2_recomputed_MW_pI") + 1
    rs = wb.create_sheet("S2_rerun_predictions", pos)
    cols = ["Xyp_name", "PD", "candidate_id", "seq_source", "ncbi_protein", "length_aa",
            "SignalP_6.0", "SecretomeP_2.0", "DeepTMHMM", "TargetP_2.0_plant",
            "WoLF_PSORT_plant_top", "NLStradamus", "NucPred_score", "NucPred_call",
            "NoD_clinod_1.3_exploratory", "differs_from_S2_Xyps"]
    rs.append(cols)
    for c in rs[1]:
        c.font = HDR_FONT

    changed = []
    for key, rec in merged.items():
        p = parse_key(key)
        old = old_rows[key]
        diff = describe_change(old, rec)
        if diff:
            changed.append((p["xyp"] or key.split("|")[0], diff))
        wolf = rec["WoLF PSORT"].split("|")[0].strip()
        rs.append([
            p["xyp"], p["pd"], key.split("|")[0] if not p["xyp"] else old["candidate_id"],
            p["seq_source"], p["ncbi"], p["length"],
            rec["SignalP 6.0"], float(rec["SecretomeP 2.0"]), rec["DeepTMHMM"],
            rec["TargetP 2.0"], wolf, rec["NLStradamus"],
            float(rec["NucPred"]),
            "NLS" if _nucpred_positive(rec["NucPred"]) else "-",
            nod.get(key, "not run"), diff or "-",
        ])
    rs.freeze_panes = "A2"
    for col, w in zip("ABCDEFGHIJKLMNOP",
                      [10, 9, 22, 16, 16, 10, 32, 14, 14, 30, 14, 34, 14, 11, 34, 60]):
        rs.column_dimensions[col].width = w

    notes = [
        "",
        "How to read this sheet",
        ("These are the predictions obtained on the sequence that is reported in Data S2, "
         "which for 48 candidates is not the sequence that was current when the filters were "
         "applied. S2_Xyps deliberately still carries the values of the original round, "
         "because the composition of the candidate set reflects the filters as they were "
         "applied; see the Methods. Where the two disagree, the last column says so."),
        ("Re-run on %s. Parameters: SignalP 6.0 (BioLib DTU/SignalP-6:0.0.56, --organism other "
         "--mode fast); SecretomeP 2.0 (Gram-negative bacteria); DeepTMHMM (defaults); "
         "TargetP 2.0 (plant); WoLF PSORT (plant); NLStradamus v1.8 standalone (two-state, "
         "posterior, threshold 0.6); NucPred (batch mode, defaults)." % TODAY),
        ("NucPred positivity: a candidate is counted as NLS-positive at a score of %.2f or "
         "above. The original round recorded the matched motif rather than the score, because "
         "only the single-sequence mode reports motifs; the batch mode used here reports "
         "scores only. On these 48 sequences the %.2f cut reproduces the original calls "
         "exactly." % (NUCPRED_CUT, NUCPRED_CUT)),
        ("SeqNLS was part of the original round and is declared in the Methods, but its web "
         "server is no longer maintained, so it could not be re-run and has no column here. "
         "It is the sole support for the NLS of Xyp2, whose sequence did not change and which "
         "is therefore not among these 48."),
        ("NoD (clinod 1.3b) is EXPLORATORY and is not part of the funnel: it predicts "
         "nucleolar localization sequences, not NLSs, and was trained on eukaryotic proteins. "
         "It is shown because it is an independent method; it returns exactly the two "
         "sequences the funnel already calls NLS-positive among these 48, Xyp1 and Xyp75, and "
         "no window above 0.5 for any of the other 46. The command-line version runs without "
         "the Jpred secondary-structure input, which the Dundee documentation states is "
         "unavailable to it."),
        ("PSORTb was recorded in the original round for visual comparison with the WoLF PSORT "
         "calls and did not contribute to the selection, so it was not re-run."),
    ]
    for text in notes:
        rs.append([text])
        if text == "How to read this sheet":
            rs.cell(row=rs.max_row, column=1).font = HDR_FONT
        else:
            rs.cell(row=rs.max_row, column=1).alignment = Alignment(wrap_text=True,
                                                                    vertical="top")
    print("S2_rerun_predictions: 48 rows, %d with a changed call" % len(changed))
    for n, d in changed:
        print("    %-8s %s" % (n, d))

    # -------------------------------------------------------------------- S7
    ws7 = wb["S7_prioritization"]
    h7 = [c.value for c in ws7[1]]
    col = ws7.max_column + 1
    ws7.cell(row=1, column=col, value="rerun_note").font = HDR_FONT
    changed_map = dict(changed)
    c_xyp = h7.index("xyp")
    n7 = 0
    for r in range(2, ws7.max_row + 1):
        x = ws7.cell(row=r, column=c_xyp + 1).value
        if x in changed_map:
            ws7.cell(row=r, column=col, value=(
                "ranked on the funnel as applied; on the deposited sequence, %s "
                "(S2_rerun_predictions)" % changed_map[x]))
            n7 += 1
        elif x in by_xyp:
            ws7.cell(row=r, column=col, value=(
                "sequence re-run, no change of call (S2_rerun_predictions)"))
            n7 += 1
    # 47, not 48: the unnamed candidate has neither an Xyp name nor a PD, and S7 carries no
    # candidate_id column, so there is nothing to match it on. It is in S2_rerun_predictions.
    print("S7_prioritization: rerun_note on %d rows (47 expected; the unnamed candidate "
          "cannot be matched in S7)" % n7)
    assert n7 == 47, n7

    # ---------------------------------------------------------------- Data S2
    wsd = wb["DataS2_Xyps_421_FASTA"]
    hd = [c.value for c in wsd[1]]
    assert hd[:3] == ["id", "length_aa", "sequence"], hd
    col_src = 4
    wsd.cell(row=1, column=col_src, value="seq_source").font = HDR_FONT
    want = {}
    for key in merged:
        p = parse_key(key)
        want[(p["xyp"], p["pd"])] = (key, seqs[_faa_key(key, seqs)])
    n_sub = 0
    for r in range(2, wsd.max_row + 1):
        ident = str(wsd.cell(row=r, column=1).value or "")
        parts = ident.split("|")
        xyp = parts[1].strip() if len(parts) > 1 else ""
        pd_ = parts[2].strip() if len(parts) > 2 else ""
        cand = parts[0].strip()
        hit = want.get((xyp, pd_))
        if hit is None and cand:
            # The unnamed candidate has no Xyp name and no PD, so it can only be matched on
            # its candidate_id, which the merged file carries in the first field of the key.
            for v in want.values():
                if v[0].split("|")[0] == cand:
                    hit = v
                    break
        if hit:
            key, seq = hit
            wsd.cell(row=r, column=2, value=len(seq))
            wsd.cell(row=r, column=3, value=seq)
            wsd.cell(row=r, column=col_src, value=parse_key(key)["seq_source"]
                     + (" %s" % parse_key(key)["ncbi"] if parse_key(key)["ncbi"] else ""))
            n_sub += 1
        else:
            wsd.cell(row=r, column=col_src, value="unchanged")
    print("DataS2: %d of 48 sequences replaced" % n_sub)
    assert n_sub == 48, n_sub

    # ---------------------------------------------------------------- index
    wsi = wb["index"]
    updates = {
        "S2": ("S2_Xyps",
               "final as the funnel as applied; deposited-sequence predictions for the 48 "
               "changed sequences are in S2_rerun_predictions"),
        "S7": ("S7_prioritization",
               "final; rerun_note names the candidates whose underlying predictions moved"),
        "Data S2": ("DataS2_Xyps_421_FASTA",
                    "final; reissued under the sequence rule, seq_source gives the origin"),
        "S9a": ("S9a_structural_nodes",
                "final; models of the changed sequences not yet re-predicted"),
    }
    for r in range(1, wsi.max_row + 1):
        k = str(wsi.cell(row=r, column=1).value or "").strip()
        if k in updates:
            sheet, status = updates[k]
            wsi.cell(row=r, column=4, value=status)
    # insert the new sheet into the index, right after S2
    for r in range(1, wsi.max_row + 1):
        if str(wsi.cell(row=r, column=1).value or "").strip() == "S2":
            wsi.insert_rows(r + 1)
            wsi.cell(row=r + 1, column=1, value="S2 (re-run)")
            wsi.cell(row=r + 1, column=2,
                     value="Deposited-sequence predictions for the 48 changed sequences, "
                           "with the differences named")
            wsi.cell(row=r + 1, column=3, value="S2_rerun_predictions")
            wsi.cell(row=r + 1, column=4, value="final")
            break
    for r in range(1, wsi.max_row + 1):
        if str(wsi.cell(row=r, column=3).value or "") == "S2_sequence_rule_pending":
            wsi.cell(row=r, column=3, value="S2_sequence_rule")
    # the open points
    op = {
        "1": ("The deposited Temecula1 annotation is the gold standard. 48 candidates change, "
              "35 of them in sequence. S2_Xyps and S7 keep the values of the funnel as it was "
              "applied, on purpose; the predictions on the deposited sequences are in "
              "S2_rerun_predictions and Data S2 has been reissued. Re-run completed %s."
              % TODAY),
        "3": ("The anchoring of the candidates to the Roary re-run is not reported as a count: "
              "the Methods state that the anchoring only relates the two runs and that the "
              "candidate set comes from the first. No table is included."),
    }
    for r in range(1, wsi.max_row + 1):
        k = str(wsi.cell(row=r, column=1).value or "").strip()
        if k in op and wsi.cell(row=r, column=2).value:
            wsi.cell(row=r, column=2, value=op[k])
    for r in range(1, wsi.max_row + 1):
        if str(wsi.cell(row=r, column=1).value or "").startswith("Supplementary tables"):
            wsi.cell(row=r, column=1,
                     value="Supplementary tables - PanEffectome manuscript, draft v5 "
                           "(predictors re-run %s)" % TODAY)
    print("index: statuses and open points updated")

    wb.save(WB_PATH)
    print("\nsaved %s (%d sheets)" % (WB_PATH.name, len(wb.sheetnames)))


def _faa_key(key: str, seqs: dict[str, str]) -> str:
    """The merged file names the nameless candidate by its candidate_id; the FASTA does not."""
    if key in seqs:
        return key
    tail = "|".join(key.split("|")[1:])
    for k in seqs:
        if k == "|" + tail or k.endswith(tail):
            return k
    raise KeyError(key)


if __name__ == "__main__":
    main()
