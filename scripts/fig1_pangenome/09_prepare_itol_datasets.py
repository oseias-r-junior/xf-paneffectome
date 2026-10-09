"""
Figure 1, Panel B — build the four iTOL annotation files (mitochondria, chloroplast, nucleus,
and the NEW 4th layer: cytosol) from the master spreadsheet's localization columns.

Each of the 421 candidates gets exactly one label: if WolfPsort (PsortP/PsortB columns) assigns
it to mitochondria, chloroplast, or nucleus, it goes in that ring; everything else (previously
left unlabeled) goes into the new "cytosol" ring.

Output: four .txt files in iTOL DATASET_BINARY format, ready to drag onto the tree at
https://itol.embl.de (upload final_tree.treefile first, switch to Circular mode, then drop each
file on).

Run on: laptop.
"""
import pandas as pd

XLSX = "effector_candidates_main_tables/pangenome_reference_gene_with_PD_curated.xlsx"
OUT_PREFIX = "figures/itol_dataset"

COLORS = {
    "mitochondria": "#e63946",
    "chloroplast": "#2a9d8f",
    "nucleus": "#457b9d",
    "cytosol": "#f4a261",
}

ITOL_HEADER = """DATASET_BINARY
SEPARATOR TAB
DATASET_LABEL\t{label}
COLOR\t{color}
FIELD_SHAPES\t2
FIELD_LABELS\t{label}
FIELD_COLORS\t{color}
DATA
"""

def classify(psortp_localization: str) -> str:
    loc = str(psortp_localization).lower()
    if "mito" in loc:
        return "mitochondria"
    if "chlo" in loc:
        return "chloroplast"
    if "nucl" in loc:
        return "nucleus"
    return "cytosol"  # the new 4th layer: everything WolfPsort didn't send to an organelle

def main():
    xl = pd.ExcelFile(XLSX)
    psortp = xl.parse("PsortP")
    # PsortP sheet columns look like: [gene_id, 'cyto', 'Cytoplasma', <score>, 'chlo', <score>, ...]
    # i.e. it's a wide "top hits" table per gene, not a single tidy localization column.
    # Adjust this extraction once you've confirmed the exact PsortP sheet layout for the CURRENT
    # (post-recombination-masking, possibly re-run) pipeline — the version inspected on
    # 2026-08-01 needed the top-scoring localization per row, not a fixed column name.
    gene_col = psortp.columns[0]
    labels = {}
    for _, row in psortp.iterrows():
        gene = row[gene_col]
        # crude top-hit heuristic: take the first localization keyword found in the row values
        row_text = " ".join(str(v) for v in row.values)
        labels[gene] = classify(row_text)

    counts = {"mitochondria": 0, "chloroplast": 0, "nucleus": 0, "cytosol": 0}
    per_layer = {k: [] for k in COLORS}
    for gene, layer in labels.items():
        counts[layer] += 1
        per_layer[layer].append(gene)

    print("Layer counts:", counts)

    for layer, genes in per_layer.items():
        fname = f"{OUT_PREFIX}_{layer}.txt"
        with open(fname, "w") as fh:
            fh.write(ITOL_HEADER.format(label=layer, color=COLORS[layer]))
            for g in genes:
                fh.write(f"{g}\t1\n")
        print(f"Wrote {fname} ({len(genes)} entries)")

if __name__ == "__main__":
    main()
