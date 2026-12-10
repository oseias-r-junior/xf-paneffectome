#!/usr/bin/env python3
"""Figure 5A -- workflow schematic, rebuilt as a vector SVG (text stays editable; no data in the panel).

Replaces the BioRender version. Same four stages, with:
  * protein-level (warm) and RNA-level (cool) colour identity shared with Figure 5B;
  * Stage 3 drawn as an area-proportional Euler diagram. The BioRender version nested the 49 NLS/TP candidates inside the
    89 with a reference counterpart; counted on XNP_pipeline.xlsx only 12 of the 49 are among the 89 (421 / 89 / 49 / 12).
Numbers below are the counted ones; change them here if the candidate table changes.

Run:  python3 xf-effectome-pangenome/scripts/fig2_secretome_transcriptome/08_fig5A_schematic.py     (from the project root)
Out:  figures/fig5A_schematic.svg   (+ .png when cairosvg is available)
"""
import math
from pathlib import Path

N_ALL, N_REF, N_TARGET, N_BOTH = 421, 89, 49, 12
W, H = 2300, 1000
FONT = "Arial, Helvetica, sans-serif"
PROT, PROT_L, PROT_M = "#a1431f", "#fcf1ea", "#efc6b0"
RNA, RNA_L, RNA_M = "#4a90b8", "#eef5fa", "#b9d6e8"
INK, MUTE, LINE = "#222222", "#6b6b6b", "#8a8a8a"

out = []
add = out.append


def text(x, y, lines, size=26, weight="400", fill=INK, anchor="start", style="normal", gap=1.22):
    if isinstance(lines, str):
        lines = [lines]
    spans = "".join(f'<tspan x="{x}" dy="{0 if i == 0 else size * gap:.1f}">{l}</tspan>' for i, l in enumerate(lines))
    add(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}" font-style="{style}">{spans}</text>')


def doc(x, y, col, tint):
    """document icon, top-left at (x, y), 52 x 66"""
    add(f'<path d="M{x},{y} h34 l18,18 v48 h-52 z" fill="#fff" stroke="{col}" stroke-width="3" stroke-linejoin="round"/>')
    add(f'<path d="M{x + 34},{y} v18 h18" fill="{tint}" stroke="{col}" stroke-width="3" stroke-linejoin="round"/>')
    for k in range(3):
        add(f'<line x1="{x + 9}" y1="{y + 32 + k * 10}" x2="{x + 43}" y2="{y + 32 + k * 10}" stroke="{col}" stroke-width="3" stroke-linecap="round" opacity=".55"/>')


def omv(cx, cy, r=34):
    add(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{PROT_M}" stroke="{PROT}" stroke-width="3.5"/>')
    add(f'<circle cx="{cx}" cy="{cy}" r="{r - 9}" fill="none" stroke="{PROT}" stroke-width="2" stroke-dasharray="3 5"/>')
    text(cx, cy + 7, "OMV", 19, "700", PROT, "middle")


def helix(cx, cy, h=76, amp=15, col=RNA):
    n = 40
    for sgn in (1, -1):
        pts = " ".join(f"{cx + sgn * amp * math.sin(i / n * 2.4 * math.pi):.1f},{cy - h / 2 + i / n * h:.1f}" for i in range(n + 1))
        add(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="4.5" stroke-linecap="round"/>')
    for i in range(1, 8):
        t = i / 8
        a = amp * math.sin(t * 2.4 * math.pi)
        add(f'<line x1="{cx - a:.1f}" y1="{cy - h / 2 + t * h:.1f}" x2="{cx + a:.1f}" y2="{cy - h / 2 + t * h:.1f}" stroke="{col}" stroke-width="2.5" opacity=".6"/>')


def ring(cx, cy, r, col, gap_deg=34):
    circ = 2 * math.pi * r
    gap = circ * gap_deg / 360
    add(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="#fff" stroke="{col}" stroke-width="13" stroke-dasharray="{circ - gap:.1f} {gap:.1f}" '
        f'transform="rotate(-75 {cx} {cy})" stroke-linecap="round"/>')


def arrow(x1, y1, x2, y2, col=LINE, w=4, head=13, both=False):
    ang = math.atan2(y2 - y1, x2 - x1)
    def hd(x, y, a):
        return (f'<path d="M{x},{y} l{-head * math.cos(a - 0.45):.1f},{-head * math.sin(a - 0.45):.1f} '
                f'M{x},{y} l{-head * math.cos(a + 0.45):.1f},{-head * math.sin(a + 0.45):.1f}" stroke="{col}" stroke-width="{w}" '
                f'stroke-linecap="round" fill="none"/>')
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" stroke-width="{w}" stroke-linecap="round"/>')
    add(hd(x2, y2, ang))
    if both:
        add(hd(x1, y1, ang + math.pi))


def lens_distance(r1, r2, target_area):
    def lens(d):
        if d >= r1 + r2:
            return 0.0
        if d <= abs(r1 - r2):
            return math.pi * min(r1, r2) ** 2
        a = r1 * r1 * math.acos((d * d + r1 * r1 - r2 * r2) / (2 * d * r1))
        b = r2 * r2 * math.acos((d * d + r2 * r2 - r1 * r1) / (2 * d * r2))
        c = 0.5 * math.sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
        return a + b - c
    lo, hi = abs(r1 - r2), r1 + r2
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lens(mid) > target_area else (lo, mid)
    return (lo + hi) / 2


add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">')
add(f'<rect width="{W}" height="{H}" fill="#fff"/>')

# ---------------- stage headers ----------------
for x, n, t in ((400, 1, "Published omics datasets"), (1070, 2, "Identity bridge"), (1650, 3, "Candidate Xyps"), (2120, 4, "Outputs")):
    text(x, 52, f"Stage {n}", 25, "400", MUTE, "middle")
    text(x, 94, t, 34, "700", INK, "middle")

# ---------------- stage 1 ----------------
def group(y0, y1, name, col, light, mid, items, icon):
    add(f'<rect x="40" y="{y0}" width="720" height="{y1 - y0}" rx="26" fill="{light}" stroke="{mid}" stroke-width="2"/>')
    icon()
    text(150, y0 + 58, name, 32, "700", col)
    y = y0 + 112
    for lines, ital in items:
        doc(86, y - 6, col, mid)
        if isinstance(lines, list):
            text(176, y + 28 - (len(lines) - 1) * 12, lines, 27)
        else:
            add(f'<text x="176" y="{y + 36}" font-family="{FONT}" font-size="27" fill="{INK}">{lines}</text>')
        y += 92

group(150, 520, "Proteomics", PROT, PROT_L, PROT_M,
      [(["Outer-membrane vesicles", "(3 strains, quantitative)"], 0), (["Extracellular vesicles"], 0),
       (["Secretome", "(two-strain comparison)"], 0)], lambda: omv(92, 209))
group(550, 920, "Transcriptomics", RNA, RNA_L, RNA_M,
      [(["RNA-seq differential", "expression"], 0), ('<tspan font-style="italic">rpfF</tspan> regulon', 1),
       (["Co-expression modules", "(WGCNA)"], 0)], lambda: helix(92, 609))

# ---------------- stage 2 ----------------
S2 = 90      # stage 2 content is centred vertically against the other columns
ring(905, 400 + S2, 82, "#4d4d4d")
ring(1235, 400 + S2, 82, "#9a9a9a")
text(905, 396 + S2, "Temecula1", 24, "700", INK, "middle"); text(905, 426 + S2, "(PD tags)", 22, "400", MUTE, "middle")
text(1235, 396 + S2, "9a5c", 24, "700", INK, "middle"); text(1235, 426 + S2, "(XF tags)", 22, "400", MUTE, "middle")
arrow(1002, 400 + S2, 1138, 400 + S2, LINE, 4, 13, both=True)
k = 345 + S2
add(f'<circle cx="1052" cy="{k}" r="13" fill="none" stroke="{MUTE}" stroke-width="4"/><line x1="1065" y1="{k}" x2="1104" y2="{k}" stroke="{MUTE}" stroke-width="4"/>'
    f'<line x1="1088" y1="{k}" x2="1088" y2="{k + 12}" stroke="{MUTE}" stroke-width="4"/><line x1="1100" y1="{k}" x2="1100" y2="{k + 10}" stroke="{MUTE}" stroke-width="4"/>')
text(1070, 560 + S2, ["reciprocal best-hit BLASTP", "+ locus-tag dictionary"], 28, "400", INK, "middle")
text(1070, 700 + S2, ["PD and XF are independent", "numbering systems"], 24, "400", MUTE, "middle", "italic")

# ---------------- stage 3 ----------------
add('<rect x="1400" y="150" width="500" height="770" rx="30" fill="#f3f1ef" stroke="#8c857f" stroke-width="3"/>')
text(1650, 212, f"{N_ALL} Xyps", 44, "700", INK, "middle")
rA = 140.0
rB = rA * math.sqrt(N_TARGET / N_REF)
d = lens_distance(rA, rB, math.pi * rA * rA * N_BOTH / N_REF)
span = rA + d + rB
cxA = 1650 - span / 2 + rA
cxB = cxA + d
cy = 520
add(f'<circle cx="{cxA:.1f}" cy="{cy}" r="{rA:.1f}" fill="#d9d9d9" fill-opacity=".85" stroke="#6b6b6b" stroke-width="3.5"/>')
add(f'<circle cx="{cxB:.1f}" cy="{cy}" r="{rB:.1f}" fill="#bfc9d3" fill-opacity=".75" stroke="#55677a" stroke-width="3.5"/>')
text((cxA - rA + (cxB - rB)) / 2 + 20, cy + 14, str(N_REF - N_BOTH), 44, "700", INK, "middle")
text((cxB + rB + (cxA + rA)) / 2 - 8, cy + 14, str(N_TARGET - N_BOTH), 44, "700", INK, "middle")
text((cxB - rB + cxA + rA) / 2, cy + 12, str(N_BOTH), 34, "700", INK, "middle")
# descriptions below, with leader lines
ya = cy + rA + 70
text(1515, ya + 4, [f"{N_REF} with a reference", "counterpart"], 25, "700", INK, "middle")
text(1790, ya + 4, [f"{N_TARGET} with NLS or", "transit peptide"], 25, "700", INK, "middle")
add(f'<line x1="1515" y1="{ya - 28}" x2="{cxA - 55:.1f}" y2="{cy + rA - 18:.1f}" stroke="#6b6b6b" stroke-width="2.5"/>')
add(f'<line x1="1790" y1="{ya - 28}" x2="{cxB + 45:.1f}" y2="{cy + rB - 14:.1f}" stroke="#55677a" stroke-width="2.5"/>')
# organelle glyphs next to the NLS / TP label
add(f'<circle cx="1752" cy="{ya + 74}" r="19" fill="#c9c2dc" stroke="#6d5f9a" stroke-width="3"/><circle cx="1752" cy="{ya + 74}" r="7" fill="#6d5f9a"/>')
add(f'<ellipse cx="1812" cy="{ya + 74}" rx="30" ry="17" fill="#cfe5cf" stroke="#4f8a4f" stroke-width="3"/>'
    f'<path d="M1792,{ya + 74} q7,-14 14,0 t14,0 t14,0" fill="none" stroke="#4f8a4f" stroke-width="2.5"/>')

# ---------------- stage 4 ----------------
arrow(1915, 520, 1975, 520, INK, 5, 16)
def card(y0, y1, label, icon):
    add(f'<rect x="1990" y="{y0}" width="260" height="{y1 - y0}" rx="24" fill="#f6f8fb" stroke="#8aa0bf" stroke-width="3"/>')
    icon(2120, (y0 + y1) / 2 - 24)
    text(2120, y1 - 74, label, 25, "700", INK, "middle")
def heat(cx, cy):
    warm = ["#fdd49e", "#fc8d59", "#d7301f", "#fee8c8"]; cool = ["#c6dbef", "#6baed6", "#2171b5", "#deebf7"]
    for r in range(4):
        for c in range(6):
            col = (warm if c < 3 else cool)[(r * 3 + c * 5) % 4]
            add(f'<rect x="{cx - 96 + c * 32}" y="{cy - 70 + r * 32}" width="30" height="30" fill="{col}"/>')
def scatter(cx, cy):
    add(f'<line x1="{cx - 84}" y1="{cy + 66}" x2="{cx + 90}" y2="{cy + 66}" stroke="{INK}" stroke-width="3"/><line x1="{cx - 84}" y1="{cy + 66}" x2="{cx - 84}" y2="{cy - 70}" stroke="{INK}" stroke-width="3"/>')
    pts = [(-50, 30, "#440154"), (-20, 42, "#3b528b"), (10, 12, "#21918c"), (30, -10, "#5ec962"), (58, -34, "#fde725"), (-30, -6, "#31688e"), (40, 30, "#440154"), (70, 8, "#21918c")]
    for x, y, c in pts:
        add(f'<circle cx="{cx + x}" cy="{cy + y}" r="9" fill="{c}"/>')
    add(f'<circle cx="{cx + 58}" cy="{cy - 34}" r="19" fill="none" stroke="#d62728" stroke-width="4"/>')
card(150, 520, ["Evidence", "per dataset"], heat)
card(550, 920, ["Prioritisation", "for bench work"], scatter)

# ---------------- cross-reference arrow ----------------
add('<defs><linearGradient id="g" gradientUnits="userSpaceOnUse" x1="60" x2="1880" y1="0" y2="0"><stop offset="0" stop-color="#c8c8c8"/><stop offset="1" stop-color="#222"/></linearGradient></defs>')
add(f'<line x1="60" y1="962" x2="1880" y2="962" stroke="url(#g)" stroke-width="5" stroke-linecap="round"/>')
add(f'<path d="M1880,962 l-18,-11 M1880,962 l-18,11" stroke="#222" stroke-width="5" stroke-linecap="round" fill="none"/>')
text(1000, 995, "cross-reference", 26, "400", INK, "middle")
add('</svg>')

Path("figures").mkdir(exist_ok=True)
svg = "\n".join(out)
Path("figures/fig5A_schematic.svg").write_text(svg, encoding="utf-8")
print("-> figures/fig5A_schematic.svg  (circle radii %.0f / %.0f px, centre distance %.0f px)" % (rA, rB, d))
try:
    import cairosvg
    cairosvg.svg2png(bytestring=svg.encode(), write_to="figures/fig5A_schematic.png", output_width=4600)
    print("-> figures/fig5A_schematic.png")
except Exception as e:                                   # PNG is only a preview; the SVG is the deliverable
    print("PNG not written:", type(e).__name__)
