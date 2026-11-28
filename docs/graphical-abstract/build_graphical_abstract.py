#!/usr/bin/env python3
"""Build the graphical abstract (SVG + PNG) for Huisman et al., eLife 2022.

Usage:  python3 docs/graphical-abstract/build_graphical_abstract.py

Writes graphical_abstract.svg (editable, live text) and graphical_abstract.png
(3x, 4800 x 3000 px) next to this script. The PNG needs `pip install cairosvg`;
without it only the SVG is written.

Every number drawn here comes from the paper (main text, Fig. 1-2, Table 2) or
from the repo's checked outputs; the source of each is listed in SOURCES below.
"""
import math
import os

BOX_H = 64
HERE = os.path.dirname(os.path.abspath(__file__))
W, H = 1600, 1000

NAVY, TEAL, ORANGE, GREY = "#1f3a5f", "#16859a", "#d9731a", "#6b7280"
LIGHT = "#f3f6fa"
FONT = "Inter, 'Liberation Sans', Helvetica, Arial, sans-serif"

# Fluorescence polarization IC50 (nM) of native 15-mers, HLA-DR401, paper Table 2.
AGREED_BINDERS = [15.8, 2117, 396.9, 113.7, 105.4, 527.0]
YEAST_ENRICHED_BINDERS = [14652, 123.2, 521.6, 18452, 67.7, 119.9, 14.4, 1121]
NON_BINDERS_GT_NM = 50000

SOURCES = """
11,040 peptides, 99% present            main text, 'Generation of yeast display libraries'
SARS-CoV-2 proteome + SARS-CoV S and N  main text
15-mers, step 1                         main text, Fig. 1a
Myc+ 29.3% / 65.0% / 74.1% (undoped)    main text (pre-selection stain, rounds 1-3)
1.6% initial stain, 500-fold null       main text (doped library)
Null library: 10 random aa, 3 stops     Methods (NNNTAANNN...TAG...TGA)
hit_u: fraction R2 > fraction R1        main text, 'metrics for enrichment'
hit_d: >= 10 reads after Round 3        main text, 'metrics for enrichment'
797 / 2,467 / 1,252 (3,264 / 3,719)     main text, Fig. 2a (3,264 = 797+2,467; 3,719 = 1,252+2,467)
1,791 of 2,467 with >=5/7 9-mer filter  main text, Fig. 2a
IC50 values, 14 binders, 2 non-binders  Table 2 (all 14 binders are in the 2,467 list: repo check
                                        against Supplementary file 1, sheet 1B)
"""


def esc(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, content, size=15, weight=400, fill="#1f2937", anchor="start", italic=False, extra=""):
    style = ' font-style="italic"' if italic else ""
    return (
        f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{style} {extra}>{esc(content)}</text>'
    )


def lines(x, y, rows, size=15, gap=1.38, **kwargs):
    return "\n".join(text(x, round(y + i * size * gap, 1), row, size=size, **kwargs) for i, row in enumerate(rows))


def rich(x, y, runs, size=15, anchor="start"):
    spans = "".join(
        f'<tspan font-weight="{weight}" fill="{fill}">{esc(run)}</tspan>' for run, weight, fill in runs
    )
    return f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}">{spans}</text>'


def panel(x, y, w, h, number, title):
    return "\n".join(
        [
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="14" fill="{LIGHT}" stroke="#d5dde8" stroke-width="1.5"/>',
            f'<circle cx="{x + 28}" cy="{y + 30}" r="15" fill="{NAVY}"/>',
            text(x + 28, y + 36, str(number), size=17, weight=700, fill="#ffffff", anchor="middle"),
            text(x + 52, y + 36, title, size=19, weight=700, fill=NAVY),
        ]
    )


def arrow(x1, y1, x2, y2, color=GREY, width=2.5):
    return (
        f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}" '
        f'marker-end="url(#arrowhead)"/>'
    )


def display_system(x0, y0):
    """Yeast cell displaying peptide-MHC-II with a 3C-site/Myc linker."""
    cx = x0 + 95
    parts = [
        f'<circle cx="{cx}" cy="{y0 + 150}" r="46" fill="#dbe9f6" stroke="{NAVY}" stroke-width="2.5"/>',
        text(cx, y0 + 156, "yeast", size=14, weight=600, fill=NAVY, anchor="middle"),
        f'<line x1="{cx}" y1="{y0 + 104}" x2="{cx}" y2="{y0 + 66}" stroke="{NAVY}" stroke-width="4"/>',
        f'<rect x="{cx - 42}" y="{y0 + 42}" width="84" height="26" rx="6" fill="#9db6d3" stroke="{NAVY}" stroke-width="2"/>',
        f'<rect x="{cx - 42}" y="{y0 + 22}" width="14" height="22" rx="5" fill="#9db6d3" stroke="{NAVY}" stroke-width="2"/>',
        f'<rect x="{cx + 28}" y="{y0 + 22}" width="14" height="22" rx="5" fill="#9db6d3" stroke="{NAVY}" stroke-width="2"/>',
    ]
    for i in range(5):
        parts.append(f'<circle cx="{cx - 20 + i * 10}" cy="{y0 + 32}" r="5.2" fill="{ORANGE}" stroke="#ffffff" stroke-width="1"/>')
    link = (
        f'<path d="M {cx + 22} {y0 + 30} C {cx + 22} {y0 - 10}, {cx + 70} {y0 - 10}, {cx + 70} {y0 + 30} '
        f'L {cx + 70} {y0 + 50} L {cx + 42} {y0 + 55}" fill="none" stroke="{GREY}" stroke-width="2.2" stroke-dasharray="1 0"/>'
    )
    parts.append(link)
    parts.append(
        f'<rect x="{cx + 59}" y="{y0 + 1}" width="22" height="14" rx="3" fill="#ffffff" stroke="{TEAL}" stroke-width="2"/>'
    )
    parts += [
        text(cx + 100, y0 + 14, "Myc tag + 3C site", size=13, weight=600, fill=TEAL),
        text(cx + 100, y0 + 30, "in the linker", size=13, fill=TEAL),
        text(cx - 8, y0 + 92, "HLA-DR (MHC-II)", size=12.5, weight=600, fill=NAVY, anchor="end"),
        text(cx - 112, y0 + 8, "15-mer peptide", size=13, weight=600, fill=ORANGE),
        f'<line x1="{cx - 22}" y1="{y0 + 13}" x2="{cx - 18}" y2="{y0 + 25}" stroke="{ORANGE}" stroke-width="1.5"/>',
    ]
    return "\n".join(parts)


def tiling(x0, y0):
    parts = [
        f'<rect x="{x0}" y="{y0}" width="260" height="14" rx="4" fill="#c4ccd8"/>',
        text(x0 + 130, y0 + 11, "viral protein", size=11, weight=600, fill="#374151", anchor="middle"),
    ]
    for i in range(5):
        parts.append(f'<rect x="{x0 + 6 + i * 9}" y="{y0 + 22 + i * 9}" width="80" height="7" rx="3" fill="{TEAL}"/>')
    parts.append(text(x0 + 138, y0 + 40, "every 15-mer window,", size=13, fill=TEAL, weight=600))
    parts.append(text(x0 + 138, y0 + 56, "sliding by 1 residue", size=13, fill=TEAL, weight=600))
    return "\n".join(parts)


def selection_round(x0, y0, w):
    steps = [
        ("Displace peptide", "competitor peptide + 3C protease,", "then HLA-DM at lower pH"),
        ("Deplete non-specific binders", "anti-AlexaFluor647 magnetic beads", "(column, 4 °C)"),
        ("Select peptide-bound MHC", "anti-Myc-AlexaFluor647 + magnetic", "column: Myc+ yeast retained"),
    ]
    parts = []
    box_h = BOX_H
    for i, (head, a, b) in enumerate(steps):
        y = y0 + i * (box_h + 14)
        parts.append(f'<rect x="{x0}" y="{y}" width="{w}" height="{box_h}" rx="9" fill="#ffffff" stroke="{NAVY}" stroke-width="1.6"/>')
        parts.append(f'<circle cx="{x0 + 20}" cy="{y + 20}" r="10" fill="{NAVY}"/>')
        parts.append(text(x0 + 20, y + 25, str(i + 1), size=13, weight=700, fill="#ffffff", anchor="middle"))
        parts.append(text(x0 + 38, y + 25, head, size=14, weight=700, fill=NAVY))
        parts.append(text(x0 + 14, y + 43, a, size=12.5, fill="#374151"))
        parts.append(text(x0 + 14, y + 58, b, size=12.5, fill="#374151"))
        if i < len(steps) - 1:
            parts.append(arrow(x0 + w / 2, y + box_h + 1, x0 + w / 2, y + box_h + 13))
    return "\n".join(parts)


def arm_box(x, y, w, h, color, head, rows):
    parts = [
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="9" fill="#ffffff" stroke="{color}" stroke-width="2.4"/>',
        f'<rect x="{x}" y="{y}" width="{w}" height="26" rx="9" fill="{color}"/>',
        f'<rect x="{x}" y="{y + 14}" width="{w}" height="12" fill="{color}"/>',
        text(x + 10, y + 18, head, size=14, weight=700, fill="#ffffff"),
        lines(x + 10, y + 46, rows, size=13, gap=1.34, fill="#1f2937"),
    ]
    return "\n".join(parts)


def venn(cx, cy):
    r, d = 98, 58
    left, right = cx - d, cx + d
    return "\n".join(
        [
            f'<circle cx="{left}" cy="{cy}" r="{r}" fill="{TEAL}" fill-opacity="0.22" stroke="{TEAL}" stroke-width="2.6"/>',
            f'<circle cx="{right}" cy="{cy}" r="{r}" fill="{ORANGE}" fill-opacity="0.22" stroke="{ORANGE}" stroke-width="2.6"/>',
            text(left - 40, cy + 8, "797", size=24, weight=700, fill=TEAL, anchor="middle"),
            text(cx, cy + 4, "2,467", size=28, weight=800, fill=NAVY, anchor="middle"),
            text(cx, cy + 26, "hits", size=14, weight=700, fill=NAVY, anchor="middle"),
            text(right + 40, cy + 8, "1,252", size=24, weight=700, fill=ORANGE, anchor="middle"),
            text(left - 36, cy + 28, "undoped", size=12, fill=TEAL, anchor="middle", weight=600),
            text(left - 36, cy + 42, "only", size=12, fill=TEAL, anchor="middle", weight=600),
            text(right + 36, cy + 28, "doped", size=12, fill=ORANGE, anchor="middle", weight=600),
            text(right + 36, cy + 42, "only", size=12, fill=ORANGE, anchor="middle", weight=600),
            text(left - 30, cy + r + 20, "hit_u: 3,264 peptides", size=14, weight=700, fill=TEAL, anchor="middle"),
            text(right + 30, cy + r + 20, "hit_d: 3,719 peptides", size=14, weight=700, fill=ORANGE, anchor="middle"),
        ]
    )


def log_x(nm, x_left, px_per_decade):
    return x_left + (math.log10(nm) - 1.0) * px_per_decade


def validation(x0, y0, w):
    """Strip plot of IC50 values on a log axis (nM)."""
    x_left = x0 + 30
    ppd = 70.0
    axis_y = y0 + 190
    parts = []
    rows = [
        (y0 + 60, TEAL, "Also predicted by NetMHCIIpan 4.0 (6)", AGREED_BINDERS),
        (y0 + 128, ORANGE, "Not predicted by NetMHCIIpan 4.0 (8)", YEAST_ENRICHED_BINDERS),
    ]
    zone_x = log_x(31622, x_left, ppd) + 18
    parts.append(
        f'<rect x="{zone_x}" y="{y0 + 34}" width="{x0 + w - 14 - zone_x}" height="{axis_y - y0 - 34}" rx="8" fill="#e5e7eb" fill-opacity="0.7"/>'
    )
    for y, color, label, values in rows:
        parts.append(text(x_left - 12, y - 18, label, size=12.5, weight=600, fill=color))
        parts.append(f'<line x1="{x_left}" y1="{y}" x2="{log_x(31622, x_left, ppd)}" y2="{y}" stroke="#d5dde8" stroke-width="1.5"/>')
        for value in values:
            parts.append(
                f'<circle cx="{round(log_x(value, x_left, ppd), 1)}" cy="{y}" r="6.5" fill="{color}" fill-opacity="0.85" stroke="#ffffff" stroke-width="1.5"/>'
            )
    nb_y = y0 + 96
    for dy in (-13, 13):
        parts.append(
            f'<circle cx="{round(zone_x + (x0 + w - 14 - zone_x) / 2, 1)}" cy="{nb_y + dy}" r="7" fill="#ffffff" stroke="{GREY}" stroke-width="2.2"/>'
        )
    parts.append(text(zone_x + (x0 + w - 14 - zone_x) / 2, y0 + 62 - 22, "2 non-", size=12.5, weight=700, fill=GREY, anchor="middle"))
    parts.append(text(zone_x + (x0 + w - 14 - zone_x) / 2, y0 + 62 - 8, "binders", size=12.5, weight=700, fill=GREY, anchor="middle"))
    parts.append(text(zone_x + (x0 + w - 14 - zone_x) / 2, nb_y + 38, "> 50 µM", size=13, weight=700, fill=GREY, anchor="middle"))
    parts.append(f'<line x1="{x_left}" y1="{axis_y}" x2="{log_x(31622, x_left, ppd)}" y2="{axis_y}" stroke="{GREY}" stroke-width="2"/>')
    for nm, label in ((10, "10 nM"), (100, "100 nM"), (1000, "1 µM"), (10000, "10 µM")):
        tx = log_x(nm, x_left, ppd)
        parts.append(f'<line x1="{tx}" y1="{axis_y}" x2="{tx}" y2="{axis_y + 6}" stroke="{GREY}" stroke-width="2"/>')
        parts.append(text(tx, axis_y + 22, label, size=12.5, fill=GREY, anchor="middle"))
    parts.append(text(x_left + 122, axis_y + 42, "IC50, fluorescence polarization (log scale)", size=12, fill=GREY, anchor="middle"))
    low, high = log_x(14.4, x_left, ppd), log_x(18452, x_left, ppd)
    parts.append(f'<path d="M {low} {y0 + 160} v 8 H {high} v -8" fill="none" stroke="{NAVY}" stroke-width="2"/>')
    parts.append(text((low + high) / 2, y0 + 182, "14.4 nM to 18.5 µM", size=14, weight=800, fill=NAVY, anchor="middle"))
    return "\n".join(parts)


def build_svg():
    out = []
    add = out.append
    add(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
        f'font-family="{FONT}">'
    )
    add(f'<title>Graphical abstract: Huisman et al. 2022, yeast display profiling of pathogen proteomes for MHC-II binding</title>')
    add(
        f'<defs><marker id="arrowhead" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" '
        f'orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="{GREY}"/></marker></defs>'
    )
    add(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')

    add(f'<rect width="{W}" height="104" fill="{NAVY}"/>')
    add(text(30, 46, "A high-throughput yeast display approach to profile pathogen proteomes for MHC-II binding", size=29, weight=800, fill="#ffffff"))
    add(text(30, 78, "Huisman et al., eLife 2022  |  doi:10.7554/eLife.78589  |  This abstract: SARS-CoV-2 + SARS-CoV library on HLA-DR401", size=16.5, fill="#c9d6e8"))

    px, py, ph = [30, 370, 750, 1170], 126, 674
    pw = [310, 350, 390, 400]

    add(panel(px[0], py, pw[0], ph, 1, "Display system and library"))
    add(display_system(px[0] + 30, py + 118))
    add(tiling(px[0] + 25, py + 330))
    add(
        lines(
            px[0] + 20,
            py + 440,
            [
                "Library: SARS-CoV-2 proteome plus",
                "SARS-CoV spike and nucleocapsid.",
            ],
            size=14,
            weight=600,
            fill=NAVY,
        )
    )
    bullets = [
        ("11,040 unique 15-mer peptides;", "99% of designed peptides present", "in each cloned yeast library"),
        ("Oligo pool (Twist) cloned into yeast", "as a peptide-MHC-II fusion", None),
        ("Alleles in the paper: HLA-DR401", "(this abstract), DR402 and DR404", None),
    ]
    y = py + 500
    for a, b, c in bullets:
        add(f'<circle cx="{px[0] + 26}" cy="{y - 5}" r="3.6" fill="{TEAL}"/>')
        rows = [r for r in (a, b, c) if r]
        add(lines(px[0] + 38, y, rows, size=13.5, gap=1.32, fill="#1f2937"))
        y += 18.5 * len(rows) + 22

    add(arrow(px[0] + pw[0] + 3, py + ph / 2, px[1] - 3, py + ph / 2))
    add(panel(px[1], py, pw[1], ph, 2, "Selection and controls"))
    add(text(px[1] + 20, py + 72, "Each round, same chemistry in both arms", size=14, weight=600, fill=GREY))
    add(selection_round(px[1] + 20, py + 86, pw[1] - 40))
    add(arrow(px[1] + pw[1] / 2, py + 86 + 3 * BOX_H + 2 * 14 + 2, px[1] + pw[1] / 2, py + 86 + 3 * BOX_H + 2 * 14 + 22))
    add(text(px[1] + pw[1] / 2, py + 86 + 3 * BOX_H + 2 * 14 + 40, "grow, then repeat", size=13, fill=GREY, anchor="middle", italic=True))
    ay = py + 86 + 3 * BOX_H + 2 * 14 + 54
    add(
        arm_box(
            px[1] + 20,
            ay,
            pw[1] - 40,
            122,
            TEAL,
            "Undoped arm: library alone",
            [
                "Three rounds of selection.",
                "Myc+ share of the pre-selection",
                "population: 29.3% (R1), 65.0% (R2),",
                "74.1% (R3). Library converges fast.",
            ],
        )
    )
    add(
        arm_box(
            px[1] + 20,
            ay + 134,
            pw[1] - 40,
            136,
            ORANGE,
            "Doped arm: stop-codon null control",
            [
                "Library doped into a 500-fold excess",
                "of null yeast (10 random residues,",
                "3 stop codons: no pMHC displayed).",
                "Initial Myc+ stain 1.6%; true binders",
                "must out-enrich the null background.",
            ],
        )
    )

    add(arrow(px[1] + pw[1] + 3, py + ph / 2, px[2] - 3, py + ph / 2))
    add(panel(px[2], py, pw[2], ph, 3, "Hit-calling rule (HLA-DR401)"))
    add(
        f'<rect x="{px[2] + 20}" y="{py + 56}" width="{pw[2] - 40}" height="52" rx="9" fill="#ffffff" stroke="{TEAL}" stroke-width="2.2"/>'
    )
    add(rich(px[2] + 32, py + 78, [("hit_u", 800, TEAL), (" (undoped arm)", 600, "#374151")], size=14.5))
    add(text(px[2] + 32, py + 98, "read fraction in Round 2 > read fraction in Round 1", size=13.5, fill="#1f2937"))
    add(
        f'<rect x="{px[2] + 20}" y="{py + 118}" width="{pw[2] - 40}" height="52" rx="9" fill="#ffffff" stroke="{ORANGE}" stroke-width="2.2"/>'
    )
    add(rich(px[2] + 32, py + 140, [("hit_d", 800, ORANGE), (" (doped arm)", 600, "#374151")], size=14.5))
    add(text(px[2] + 32, py + 160, "at least 10 reads after Round 3", size=13.5, fill="#1f2937"))
    add(text(px[2] + pw[2] / 2, py + 204, "hit  =  hit_u  AND  hit_d", size=22, weight=800, fill=NAVY, anchor="middle"))
    add(venn(px[2] + pw[2] / 2, py + 340))
    add(
        f'<rect x="{px[2] + 20}" y="{py + 482}" width="{pw[2] - 40}" height="92" rx="12" fill="{NAVY}"/>'
    )
    add(text(px[2] + pw[2] / 2, py + 524, "2,467 hits", size=36, weight=800, fill="#ffffff", anchor="middle"))
    add(text(px[2] + pw[2] / 2, py + 554, "of 11,040 library peptides on HLA-DR401", size=14.5, weight=600, fill="#c9d6e8", anchor="middle"))
    add(
        lines(
            px[2] + 22,
            py + 600,
            [
                "1,791 of the 2,467 also lie in a 9-mer enriched in",
                "at least 5 of its 7 overlapping 15-mers (optional filter).",
                "Venn areas not to scale.",
            ],
            size=12.5,
            fill="#374151",
        )
    )

    add(arrow(px[2] + pw[2] + 3, py + ph / 2, px[3] - 3, py + ph / 2))
    add(panel(px[3], py, pw[3], ph, 4, "Binder validation by FP assay"))
    add(text(px[3] + 20, py + 66, "Competition fluorescence polarization on native", size=13.5, fill="#374151"))
    add(text(px[3] + 20, py + 83, "15-mers, HLA-DR401 (Table 2)", size=13.5, fill="#374151"))
    add(validation(px[3] + 4, py + 112, pw[3]))
    add(
        f'<rect x="{px[3] + 20}" y="{py + 356}" width="{pw[3] - 40}" height="92" rx="12" fill="#ffffff" stroke="{NAVY}" stroke-width="2"/>'
    )
    add(rich(px[3] + 34, py + 388, [("14 of 14", 800, NAVY), (" tested hits bind HLA-DR401", 600, "#1f2937")], size=16))
    add(text(px[3] + 34, py + 410, "IC50 14.4 nM to 18.5 µM; all 14 are in the 2,467 hits", size=13.5, fill="#1f2937"))
    add(rich(px[3] + 34, py + 436, [("2 of 2", 800, GREY), (" agreed non-binders: IC50 > 50 µM", 600, "#1f2937")], size=14))
    add(
        lines(
            px[3] + 22,
            py + 482,
            [
                "Yeast display found 8 binders that NetMHCIIpan 4.0",
                "did not predict (14 nM to 18 µM), showing the assay",
                "complements computational prediction.",
            ],
            size=13.5,
            fill="#374151",
        )
    )
    add(
        lines(
            px[3] + 22,
            py + 560,
            [
                "Table 2 also lists 3 NetMHCIIpan-predicted peptides",
                "that did not enrich, plus an HA control; not shown.",
            ],
            size=12,
            fill=GREY,
        )
    )

    add(f'<rect x="30" y="820" width="1540" height="128" rx="14" fill="#fff7ed" stroke="{ORANGE}" stroke-width="2"/>')
    add(text(52, 852, "What a hit means", size=18, weight=800, fill=ORANGE))
    add(
        lines(
            52,
            880,
            [
                "A hit is a library peptide that was enriched in both selection arms (hit_u AND hit_d). It is a binding candidate from a pooled yeast display",
                "screen, not a confirmed binder. Binding was confirmed separately by fluorescence polarization for the 14 tested hits listed in Table 2",
                "(IC50 14.4 nM to 18.5 µM), while 2 agreed non-binders showed IC50 > 50 µM.",
            ],
            size=15.5,
            gap=1.42,
            fill="#1f2937",
        )
    )
    add(
        text(
            30,
            975,
            "Numbers are from the paper (main text, Fig. 1-2, Table 2; Supplementary file 1). hit_u / hit_d are shorthand for the paper's undoped and doped enrichment criteria.",
            size=12,
            fill=GREY,
        )
    )
    add(
        text(
            30,
            991,
            "Figure drawn from the published study, not from a re-analysis. Peptide, MHC and cell shapes are schematic.",
            size=12,
            fill=GREY,
        )
    )
    add("</svg>")
    return "\n".join(out)


def main():
    svg = build_svg()
    svg_path = os.path.join(HERE, "graphical_abstract.svg")
    with open(svg_path, "w", encoding="utf-8") as handle:
        handle.write(svg + "\n")
    print("wrote", svg_path)
    try:
        import cairosvg
    except ImportError:
        print("cairosvg not installed; skipped PNG")
        return
    png_path = os.path.join(HERE, "graphical_abstract.png")
    cairosvg.svg2png(url=svg_path, write_to=png_path, output_width=W * 3, output_height=H * 3, background_color="white")
    print("wrote", png_path)


if __name__ == "__main__":
    main()
