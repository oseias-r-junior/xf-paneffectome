"""
Figure 5 — extract the three CONFIRMED final phenotype panels directly from the notebook cell
outputs (they're cached as base64 PNGs inside the .ipynb JSON, no need to re-run the notebooks
or chase the raw CSVs, which are likely still on the external HD).

Confirmed panels (2026-09 conversation with Oseias):
  A) growth curve + AUC: OD_plotter.ipynb, the cell block using 240826_reads.csv / 240826_map_3.csv
     (the one with ANOVA + Tukey HSD already computed)
  B) biofilm: biofilm_formation.ipynb, the only version
  C) qPCR: qPCR_calculator.ipynb, the cell using qpcr_data_240823.csv, final ("3rd version")
     iteration with the per-replicate grey-scale legend

Run on: laptop.
"""
import json
import base64
from pathlib import Path

NOTEBOOK_DIR = Path("jupyter_notebooks")
OUT_DIR = Path("figures/fig5")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def extract_image(notebook_path: Path, match_fn, out_name: str):
    nb = json.load(open(notebook_path))
    for i, cell in enumerate(nb["cells"]):
        if cell["cell_type"] != "code":
            continue
        src = "".join(cell.get("source", []))
        if not match_fn(src):
            continue
        for j, output in enumerate(cell.get("outputs", [])):
            data = output.get("data", {})
            if "image/png" in data:
                img_b64 = data["image/png"]
                if isinstance(img_b64, list):
                    img_b64 = "".join(img_b64)
                out_path = OUT_DIR / f"{out_name}_cell{i}_{j}.png"
                out_path.write_bytes(base64.b64decode(img_b64))
                print(f"Wrote {out_path} (from cell {i} of {notebook_path.name})")


def main():
    # Panel A — growth curve + AUC (240826 block). NOTE: two cells in this notebook load
    # 240826_reads.csv/240826_map_3.csv — an early draft (no stats) and the refined "3rd
    # experiment" block with ANOVA + Tukey HSD. Verified by direct execution (2026-09): the LATER
    # matching cell is the one with two image outputs (line plot + AUC boxplot) and is the one to
    # use; take the last match only, same approach as the qPCR panel below.
    od_path = NOTEBOOK_DIR / "OD_plotter.ipynb"
    nb_od = json.load(open(od_path))
    od_matches = [
        i for i, c in enumerate(nb_od["cells"])
        if c["cell_type"] == "code"
        and "240826_reads.csv" in "".join(c.get("source", []))
        and "240826_map_3.csv" in "".join(c.get("source", []))
        and any("image/png" in o.get("data", {}) for o in c.get("outputs", []))
    ]
    print(f"Cells referencing 240826 data with image output: {od_matches}")
    if od_matches:
        final_od_idx = od_matches[-1]
        cell = nb_od["cells"][final_od_idx]
        for j, output in enumerate(cell.get("outputs", [])):
            data = output.get("data", {})
            if "image/png" in data:
                img_b64 = data["image/png"]
                if isinstance(img_b64, list):
                    img_b64 = "".join(img_b64)
                out_path = OUT_DIR / f"panel_A_growth_AUC_cell{final_od_idx}_{j}.png"
                out_path.write_bytes(base64.b64decode(img_b64))
                print(f"Wrote {out_path} (confirmed final growth/AUC panel, cell {final_od_idx}; "
                      f"output 0 = growth curve, output 1 = AUC boxplot with stats)")
    else:
        print("WARNING: no matching growth-curve cell found — check notebook hasn't changed since 2026-09.")

    # Panel B — biofilm (only one version exists)
    extract_image(
        NOTEBOOK_DIR / "biofilm_formation.ipynb",
        lambda src: True,  # single version, no filter needed
        "panel_B_biofilm",
    )

    # Panel C — qPCR (240823, take the LAST matching cell — it's the "3rd version" with the
    # bio_replica grey-scale legend, confirmed as final). Two cells reference 240823.csv in this
    # notebook (verified 2026-09); we want the later one specifically, so extract by index rather
    # than by source match.
    qpcr_path = NOTEBOOK_DIR / "qPCR_calculator.ipynb"
    nb = json.load(open(qpcr_path))
    matching_cells = [
        i for i, c in enumerate(nb["cells"])
        if c["cell_type"] == "code" and "qpcr_data_240823.csv" in "".join(c.get("source", []))
        and any("image/png" in o.get("data", {}) for o in c.get("outputs", []))
    ]
    print(f"\nCells referencing qpcr_data_240823.csv with image output: {matching_cells}")
    if matching_cells:
        final_cell_idx = matching_cells[-1]  # confirmed: the later cell is the final version
        # Extract directly by index (simpler and unambiguous vs. re-matching by source text):
        cell = nb["cells"][final_cell_idx]
        for j, output in enumerate(cell.get("outputs", [])):
            data = output.get("data", {})
            if "image/png" in data:
                img_b64 = data["image/png"]
                if isinstance(img_b64, list):
                    img_b64 = "".join(img_b64)
                out_path = OUT_DIR / f"panel_C_qpcr_cell{final_cell_idx}_{j}.png"
                out_path.write_bytes(base64.b64decode(img_b64))
                print(f"Wrote {out_path} (confirmed final qPCR panel, cell {final_cell_idx})")
    else:
        print("WARNING: no matching qPCR cell found — check notebook hasn't changed since 2026-09.")

    print("\nDone. Check figures/fig5/ — you may get more images than needed (e.g. the raw growth")
    print("curve alongside the AUC boxplot); pick the confirmed panel per GUIDE.md §5 and discard")
    print("the rest, or crop/compose in Illustrator/Inkscape into the final multi-panel Figure 5.")


if __name__ == "__main__":
    main()
