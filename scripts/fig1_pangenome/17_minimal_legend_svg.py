#!/usr/bin/env python3
"""Figure 1, Panel B -- replace the three iTOL gradient legend boxes by ONE minimal legend (vector, editable).

INPUT   figures/fig1_B.svg                 iTOL export (tree + rings + three 12-step gradient legends, no subspecies legend)
OUTPUT  figures/fig1_B_minimal_legend.svg  same tree, legends removed, one compact block added (no boxes):
          Subspecies   five coloured squares (same colours as the ring/shading), italic epithets
          Xyps per 1,000 genes (outer -> inner ring)   one short gradient bar per localisation, with ONLY min and max
The gradient steps are the exact fills iTOL used (read from the SVG), so the legend matches the rings. Min/max come from the
datasets in figures/itol_fig1B (the numbers behind the rings), not from iTOL's rounded labels. Everything is plain <rect>/<text>
(Arial), so PowerPoint/Illustrator can edit it. The tree, rings, support values and scale bar are NOT touched.
Run from the project root `paper_pan_effectome` (any python 3, standard library only).
"""
import copy
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path.cwd()
SRC = ROOT / "figures/fig1_B.svg"
OUT = ROOT / "figures/fig1_B_minimal_legend.svg"
DATA = ROOT / "figures/itol_fig1B"
SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
q = lambda t: f"{{{SVG}}}{t}"

SUBSPECIES = [("fastidiosa", "#1f77b4"), ("multiplex", "#2ca02c"), ("pauca", "#d62728"), ("morus", "#ff7f0e"), ("sandyi", "#9467bd")]
RINGS = [("Chloroplast", "chloroplast"), ("Mitochondria", "mitochondria"), ("Nucleus", "nucleus")]  # outer -> inner
X0, Y0 = 30, 118        # top-left of the block (the iTOL 'Tree scale' bar sits above, at y ~ 62)


def txt(parent, x, y, s, size=12, bold=False, italic=False, anchor="start", fill="#000000"):
    t = ET.SubElement(parent, q("text"), {"x": f"{x}", "y": f"{y}", "fill": fill, "font-family": "Arial", "font-size": f"{size}",
                                          "font-weight": "bold" if bold else "normal", "text-anchor": anchor})
    if italic:
        t.set("font-style", "italic")
    t.text = s
    return t


def main():
    tree = ET.parse(SRC)
    root = tree.getroot()
    lh = next(c for c in root if c.get("id") == "legendHolder")
    fills, titles = {}, {}
    for g in list(lh):
        title = "".join(g.findall(q("text"))[0].itertext())
        key = title.split()[0].lower()
        fills[key] = [r.get("fill") for r in g.findall(q("rect"))[1:]]   # [0] is the white box of the legend
        titles[key] = title
        lh.remove(g)
    print("legend boxes removed:", list(titles.values()))

    g = ET.SubElement(lh, q("g"), {"id": "minimalLegend"})
    y = Y0
    txt(g, X0, y, "Subspecies", 13, bold=True)
    for name, col in SUBSPECIES:
        y += 18
        ET.SubElement(g, q("rect"), {"x": f"{X0}", "y": f"{y - 10}", "width": "11", "height": "11", "fill": col})
        txt(g, X0 + 17, y, name, 12, italic=True)
    y += 34
    txt(g, X0, y, "Xyps per 1,000 genes", 13, bold=True)
    txt(g, X0, y + 14, "rings, outer to inner", 10, fill="#666666")
    y += 34
    bar_x, bar_w = X0 + 82, 66
    for label, key in RINGS:
        vals = [float(l.split("\t")[1]) for l in (DATA / f"dataset_heatmap_{key}_per1k.txt").read_text().split("DATA\n")[1].splitlines() if l]
        lo, hi = min(vals), max(vals)
        cols = fills[key]
        w = bar_w / len(cols)
        txt(g, X0, y + 9, label, 12)
        for i, c in enumerate(cols):
            ET.SubElement(g, q("rect"), {"x": f"{bar_x + i * w:.2f}", "y": f"{y}", "width": f"{w:.2f}", "height": "11", "fill": c})
        ET.SubElement(g, q("rect"), {"x": f"{bar_x}", "y": f"{y}", "width": f"{bar_w}", "height": "11", "fill": "none", "stroke": "#8c8c8c",
                                     "stroke-width": "0.6"})
        txt(g, bar_x, y + 23, f"{lo:.1f}", 10, anchor="start")
        txt(g, bar_x + bar_w, y + 23, f"{hi:.1f}", 10, anchor="end")
        print(f"  {label}: {lo:.1f} - {hi:.1f}  ({len(cols)} steps)")
        y += 36
    tree.write(OUT, encoding="utf-8", xml_declaration=False)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
