#!/usr/bin/env python3
"""Figure 1, Panel B -- enlarge the bootstrap (UFBoot) numbers of the SVG by a factor of the ORIGINAL font size.

Only the 101 <text> elements of the iTOL group `bootstrapHolder` are touched (the strain labels live in `treeHolder` and some
strain names are numbers -- 11399, 32, 3124 -- so text is never selected by its content). For each one:
    font-size  = original * factor        (15 -> 15 * factor)
    y          = original * factor        keeps the baseline offset proportional, so the number stays centred on its node
The text itself, x, the rotation and everything else are left as they are. The values are checked to be identical afterwards.

Usage (from the project root `paper_pan_effectome`):
    python 18_scale_bootstrap_font.py [--factor 1.3] [--src figures/fig1_B_minimal_legend.svg] [--out figures/fig1_B_minimal_legend_bootstrap_large.svg]
"""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
q = lambda t: f"{{{SVG}}}{t}"


def bootstrap_texts(root):
    main = next(c for c in root if c.get("id") == "mainHolder")
    bh = next(c for c in main if c.get("id") == "bootstrapHolder")
    return bh, list(bh.iter(q("text")))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--factor", type=float, default=1.3)
    ap.add_argument("--src", default="figures/fig1_B_minimal_legend.svg")
    ap.add_argument("--out", default="figures/fig1_B_minimal_legend_bootstrap_large.svg")
    a = ap.parse_args()
    tree = ET.parse(a.src)
    root = tree.getroot()
    bh, texts = bootstrap_texts(root)
    before = ["".join(t.itertext()) for t in texts]
    size0 = {t.get("font-size") for t in texts}
    assert len(size0) == 1, f"unexpected mixed font sizes: {size0}"
    s0 = float(next(iter(size0)))
    for t in texts:
        t.set("font-size", f"{s0 * a.factor:g}")
        t.set("y", f"{float(t.get('y')) * a.factor:.4f}".rstrip("0").rstrip("."))
    if bh.get("font-size"):
        bh.set("font-size", f"{s0 * a.factor:g}")
    tree.write(a.out, encoding="utf-8", xml_declaration=False)
    # checks on the written file
    r2 = ET.parse(a.out).getroot()
    _, t2 = bootstrap_texts(r2)
    after = ["".join(t.itertext()) for t in t2]
    print(f"bootstrap texts: {len(texts)}; font-size {s0:g} -> {s0 * a.factor:g} (x{a.factor}); values unchanged: {before == after}")
    print("labels untouched:", {t.get('font-size') for t in r2.iter(q('text')) if t.get('font-size') == '29'} == {'29'})
    print("wrote", a.out)


if __name__ == "__main__":
    main()
