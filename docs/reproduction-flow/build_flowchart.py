#!/usr/bin/env python3
"""Generate the two flowchart SVGs in this folder (stdlib only).

    python3 docs/reproduction-flow/build_flowchart.py

Every number in the charts comes from results/comparison.md, README.md or
data/runs.tsv. Edit the text in the STEPS / DETAIL sections below and re-run,
or open the .svg files directly in Inkscape / Figma / draw.io and edit by hand.
"""

import os
import textwrap
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))

SANS = "Arial, Arimo, Helvetica, sans-serif"
MONO = "'DejaVu Sans Mono', Consolas, Menlo, monospace"

STYLE = {
    "code": dict(fill="#DCEBFF", stroke="#2563EB", badge="#2563EB"),
    "non": dict(fill="#FFF1CC", stroke="#D97706", badge="#D97706"),
    "decision": dict(fill="#EDE3FF", stroke="#7C3AED", badge="#7C3AED"),
}
TONE = {"bad": "#B91C1C", "good": "#15803D", "neutral": "#1F2937"}

W_BOX = 370
GAP = 50
MARGIN = 65
COLS = 6
ROW_GAP = 105
PAD = 18


def wrap(text, width_px, font_px, factor):
    chars = max(8, int(width_px / (font_px * factor)))
    return textwrap.wrap(text, chars, break_long_words=False, break_on_hyphens=False) or [""]


class Svg:
    def __init__(self, width):
        self.width = width
        self.parts = []

    def add(self, s):
        self.parts.append(s)

    def text(self, x, y, lines, size, fill="#1F2937", weight="normal", family=SANS, lh=None, anchor="start"):
        lh = lh or size * 1.3
        out = [f'<text x="{x}" y="{y}" font-family="{family}" font-size="{size}" '
               f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">']
        for i, line in enumerate(lines):
            dy = 0 if i == 0 else lh
            out.append(f'<tspan x="{x}" dy="{dy}">{escape(line)}</tspan>')
        out.append("</text>")
        self.add("".join(out))
        return y + lh * (len(lines) - 1) + lh

    def rect(self, x, y, w, h, fill, stroke, sw=3, rx=14, extra=""):
        self.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
                 f'stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def arrow_path(self, d):
        self.add(f'<path d="{d}" fill="none" stroke="#374151" stroke-width="4" '
                 f'stroke-linejoin="round" marker-end="url(#arrow)"/>')

    def render(self, height):
        defs = ('<defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5" '
                'markerHeight="5" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#374151"/></marker></defs>')
        body = "\n".join(self.parts)
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.width}" height="{height}" '
                f'viewBox="0 0 {self.width} {height}">\n{defs}\n'
                f'<rect width="{self.width}" height="{height}" fill="#FFFFFF"/>\n{body}\n</svg>\n')


# ---------------------------------------------------------------- box layout

def box_content(box, w):
    """Wrapped text for a box: returns dict of line lists and the height needed."""
    inner = w - 2 * PAD
    title_x_off = 52  # room for the number badge
    title = wrap(box["title"], inner - title_x_off, 24, 0.58)
    why = wrap(box["why"], inner, 20, 0.52) if box.get("why") else []
    bullets = []
    for b in box.get("bullets", []):
        bullets.append(wrap(b, inner - 20, 19, 0.52))
    res = [(wrap(t, inner, 20, 0.58), tone) for t, tone in box.get("res", [])]
    ref = []
    for r in box.get("ref", []):
        ref.extend(wrap(r, inner, 16, 0.62))
    h = PAD + max(len(title) * 30, 40) + 8
    h += len(why) * 26 + (8 if why else 0)
    for b in bullets:
        h += len(b) * 25 + 5
    for lines, _ in res:
        h += len(lines) * 26 + 6
    h += (len(ref) * 21 + 10) if ref else 0
    h += PAD + 6
    return dict(title=title, why=why, bullets=bullets, res=res, ref=ref, h=h)


def draw_box(svg, box, x, y, w, h, content):
    st = STYLE[box["kind"]]
    svg.add(f'<g id="{box["id"]}">')
    svg.rect(x, y, w, h, st["fill"], st["stroke"])
    cx, cy = x + PAD + 18, y + PAD + 18
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="19" fill="{st["badge"]}"/>')
    svg.text(cx, cy + 8, [box["num"]], 22, fill="#FFFFFF", weight="bold", anchor="middle")
    svg.text(x + PAD + 48, y + PAD + 26, content["title"], 24, weight="bold", lh=30)
    cur = y + PAD + max(len(content["title"]) * 30, 40) + 8
    if content["why"]:
        svg.text(x + PAD, cur + 20, content["why"], 20, fill="#374151", lh=26)
        cur += len(content["why"]) * 26 + 8
    for b in content["bullets"]:
        svg.add(f'<circle cx="{x + PAD + 5}" cy="{cur + 13}" r="3.5" fill="#374151"/>')
        svg.text(x + PAD + 20, cur + 19, b, 19, fill="#374151", lh=25)
        cur += len(b) * 25 + 5
    for lines, tone in content["res"]:
        svg.text(x + PAD, cur + 20, lines, 20, fill=TONE[tone], weight="bold", lh=26)
        cur += len(lines) * 26 + 6
    if content["ref"]:
        svg.text(x + PAD, cur + 16, content["ref"], 16, fill="#4B5563", family=MONO, lh=21)
    svg.add("</g>")


def col_x(i):
    return MARGIN + i * (W_BOX + GAP)


def draw_diamond(svg, box, x, y, w, h, lines):
    st = STYLE["decision"]
    svg.add(f'<g id="{box["id"]}">')
    svg.add(f'<polygon points="{x + w / 2},{y} {x + w},{y + h / 2} {x + w / 2},{y + h} {x},{y + h / 2}" '
            f'fill="{st["fill"]}" stroke="{st["stroke"]}" stroke-width="3"/>')
    cx, cy = x + w / 2, y + h / 2
    svg.add(f'<circle cx="{cx}" cy="{cy - h * 0.30}" r="19" fill="{st["badge"]}"/>')
    svg.text(cx, cy - h * 0.30 + 8, [box["num"]], 22, fill="#FFFFFF", weight="bold", anchor="middle")
    svg.text(cx, cy - 34, ["DECISION POINT"], 17, fill=st["stroke"], weight="bold", anchor="middle")
    svg.text(cx, cy - 4, lines, 22, weight="bold", anchor="middle", lh=28)
    svg.add("</g>")


# ---------------------------------------------------------------- overview

def build_overview():
    svg = Svg(2600)
    width = svg.width

    svg.text(MARGIN, 80, ["How we reproduced Huisman et al. (eLife 2022): from choosing the data to checking the hits"],
             46, weight="bold")
    svg.text(MARGIN, 125, [
        "Yeast-display selection of 15-aa SARS-CoV / SARS-CoV-2 peptides on HLA-DR401  |  BioProject PRJNA806475  |  "
        "repo: Jerrell-Tisnado/display-selection-analysis  |  read left to right, row by row"],
        24, fill="#4B5563")

    A = [
        dict(id="step-01", num="1", kind="non", title="Survey candidate datasets",
             why="Find a public selection experiment with raw paired reads, an unselected input and a published answer to check against.",
             ref=["5 candidates ranked, 2 more checked and set aside", "docs/display-dataset-candidates.md (Project Agent Store)"]),
        dict(id="step-02", num="2", kind="non", title="Choose PRJNA806475",
             why="Ranked #1: paired-end reads, unselected Round 0, positive and negative fractions, a doped null arm, plus the authors' hit list, supplement and binding data.",
             ref=["50 runs, 19.62M read pairs, 3.10 GB"]),
        dict(id="step-03", num="3", kind="non", title="Read the paper and supplement",
             why="Learn the library (11,040 15-mers), the selection rounds, and what the authors call a binder.",
             res=[("Authors' DR401 hit list: 2,467 15-mers", "neutral")],
             ref=["eLife 10.7554/eLife.78589", "Supplementary file 1 (sheets 1A, 1B)"]),
        dict(id="step-04", num="4", kind="non", title="Pick 3 runs for a first attempt",
             why="Round 0 (unselected), Round 3 positive and Round 3 negative: enough to compute enrichment and subtract a background.",
             ref=["SRR18002499 (R0)", "SRR18002482 (R3+)", "SRR18002479 (R3-)"]),
        dict(id="step-05", num="5", kind="non", title="Download reads and check md5",
             why="Make sure every file is complete and identical to the ENA copy before trusting any result.",
             res=[("All md5 sums matched (12 files by the end)", "good")],
             ref=["scripts/download_data.sh", "data/runs.tsv", "commit 3a29bca"]),
    ]
    B = [
        dict(id="step-06", num="6", kind="code", title="Merge read pairs",
             why="Forward and reverse reads overlap; combining them fixes sequencing errors and gives one full-length read.",
             ref=["displayseq/merge.py", "tests/test_merge.py", "commit 4dcf488"]),
        dict(id="step-07", num="7", kind="code", title="Find flanks, cut out and filter the peptide",
             why="Constant DNA on each side marks the 15-aa peptide; drop wrong-length reads and reads likely to contain errors.",
             ref=["displayseq/extract.py", "tests/test_count.py", "commit c6aca41"]),
        dict(id="step-08", num="8", kind="code", title="Count unique peptides",
             why="Turn raw reads into a table: how many times each peptide was seen in each sample.",
             res=[("Unique sequences R0 / R3+ / R3-: 21,488 / 18,393 / 19,114", "neutral")],
             ref=["displayseq count", "displayseq/count.py", "commit c6aca41"]),
        dict(id="step-09", num="9", kind="code", title="Compute enrichment",
             why="Compare how common each peptide is after selection vs before (log2 fold change) with a noise estimate.",
             ref=["displayseq enrich", "displayseq/enrichment.py", "tests/test_enrichment.py", "commit b5da4ec"]),
        dict(id="step-10", num="10", kind="code", title="Call hits: first rule (background-subtracted)",
             why="Hit = at least 10 reads and 2x up vs unselected AND vs the negative fraction, beyond 3 standard errors.",
             res=[("774 hits", "neutral")],
             ref=["displayseq/cli.py", "tests/test_cli.py", "commit 950dce4"]),
        dict(id="step-11", num="11", kind="code", title="Compare with the authors' 2,467 hits",
             why="Do our counts and hits agree with the published list?",
             res=[("Counts agree (Spearman 0.97-0.99). 765 of 774 hits are theirs (98.8%), but we find only 31.0% of their 2,467.", "bad")],
             ref=["scripts/compare_to_paper.py", "results/comparison.md", "commits ea140bb, 951e0b1"]),
    ]
    C_left = dict(id="step-12", num="12", kind="code", title="Check against 14 binders and 2 non-binders",
                  why="Measured binding strengths (IC50, Table 2) tell us which peptides truly bind.",
                  res=[("First rule finds 9 of 14 binders (0 of 2 non-binders called)", "bad")],
                  ref=["Table 2, fluorescence polarization", "ad-hoc check; result in README, not a committed script"])
    C_diamond = dict(id="step-13", num="13", kind="decision")
    C_rest = [
        dict(id="step-14", num="14", kind="code", title="Audit our own pipeline for bugs",
             why="Rule out our code first: merge, flanks, normalization, and whether negative-vs-unselected is computed like positive-vs-unselected.",
             res=[("No bug found: authors' own counts give 756 hits, ours 774", "good")],
             ref=["displayseq/enrichment.py", "tests/test_enrichment.py (symmetry test)", "commit 812464e"]),
        dict(id="step-15", num="15", kind="non", title="Re-read the paper's hit rule",
             why="Which samples and thresholds define a hit, and is a negative fraction used at all?",
             res=[("Rule: freq(R2+) > freq(R1+) AND doped R3 >= 10 reads. No negative fraction.", "neutral")],
             ref=["main text, Methods, Fig. 1 legends"]),
        dict(id="step-16", num="16", kind="code", title="Test whether R3- is really a null",
             why="Do the missed hits look like binders in R3-, or like poorly sampled non-binders?",
             res=[("57.1% of R3- reads are from the 2,467 hits (R0 23.2%, R1- 8.9%). Missed hits: median 47 reads in R3-.", "bad")],
             ref=["scripts/compare_to_paper.py (breakdown)", "other analyses ad hoc, numbers in README"]),
        dict(id="step-17", num="17", kind="non", title="Diagnosis: definition, not a bug",
             why="R3- is the column flow-through of an already-converged pool, not a null. Subtracting it removes true binders.",
             res=[("1,599 of the paper's 2,467 hits lost; includes the 14.4 nM binder", "bad")],
             ref=["README, section: Why background-subtracted misses 1,599"]),
    ]
    D_left = [
        dict(id="step-18", num="18", kind="non", title="Download 3 more runs",
             why="The samples the paper's rule really uses: Round 1 and 2 positives and doped Round 3.",
             res=[("md5 sums matched", "good")],
             ref=["SRR18002496 (R1+)", "SRR18002489 (R2+)", "SRR18002457 (doped R3)", "download_data.sh --all, commit 0151a5f"]),
        dict(id="step-19", num="19", kind="code", title="Keep all three rules as options",
             why="Thresholds fixed in advance and not tuned to match the paper.",
             res=[("39 tests pass (34 at v1)", "good")],
             ref=["--criterion option in", "displayseq/enrichment.py, cli.py", "commit 812464e"]),
    ]
    D_right = dict(id="step-21", num="21", kind="code", title="Tests, README and pull request",
                   why="Make it re-runnable and reviewable: synthetic-read tests, results and caveats in the README, one-command script.",
                   ref=["tests/", "README.md", "scripts/run_pipeline.sh", "PR #1, commits c25d8dd, 0151a5f"])

    contA = [box_content(b, W_BOX) for b in A]
    contB = [box_content(b, W_BOX) for b in B]
    contC = [box_content(C_left, W_BOX)] + [box_content(b, W_BOX) for b in C_rest]
    contD = [box_content(b, W_BOX) for b in D_left] + [box_content(D_right, W_BOX)]

    hA = max([c["h"] for c in contA] + [300])
    hB = max(c["h"] for c in contB)
    hC = max([c["h"] for c in contC] + [330])

    panel_w = 3 * W_BOX + 2 * GAP
    card_w = (panel_w - 2 * PAD - 2 * 20) // 3
    panel_head = dict(title="Run all three rules on the same data, compare with the authors' 2,467",
                      why="Same FASTQ-derived counts, thresholds fixed beforehand. Precision and recall are against the authors' list.",
                      ref=["scripts/compare_to_paper.py --extra", "scripts/run_pipeline.sh --all", "results/comparison.md, commit 0151a5f"])
    ph = box_content(panel_head, panel_w - 2 * PAD + 2 * PAD)
    cards = [
        dict(name="background-subtracted", tag="v1, first attempt", color="#B91C1C",
             how="R3+ vs R0 and vs R3-", hits="774 hits", pr="98.8% precision", rc="31.0% recall", bd="9 of 14 binders",
             note="Misses true binders: R3- is not a null."),
        dict(name="unselected-only", tag="middle case", color="#B45309",
             how="R3+ vs R0 only, same thresholds", hits="1,739 hits", pr="96.3% precision", rc="67.9% recall", bd="13 of 14 binders",
             note="No negative fraction, no doped arm."),
        dict(name="paper-ratio + doped", tag="the paper's rule", color="#15803D",
             how="R2+ > R1+ and doped R3 >= 10 reads", hits="2,528 hits", pr="94.7% precision", rc="97.1% recall", bd="14 of 14 binders",
             note="Matches the authors' two-arm design."),
    ]
    card_h = 300
    panel_h = PAD + 44 + (len(ph["why"]) * 26 + 8) + 20 + card_h + 14 + len(ph["ref"]) * 21 + 10 + 60 + PAD
    hD = max([c["h"] for c in contD] + [panel_h])

    y = 215
    rows = []

    def band(label, y, h, fill, text_fill):
        svg.add(f'<rect x="{MARGIN - 28}" y="{y - 58}" width="{width - 2 * MARGIN + 56}" height="{h + 58 + 26}" rx="22" fill="{fill}"/>')
        svg.text(MARGIN, y - 22, [label], 28, weight="bold", fill=text_fill)

    row_defs = [("A.  Choose the data and learn the method  (non-coding)", hA, "#F3F4F6", "#374151"),
                ("B.  Build the pipeline and make a first attempt  (coding, each step has tests on synthetic reads)", hB, "#EAF2FF", "#1D4ED8"),
                ("C.  Check against the paper, hit a problem, and diagnose it  (the detour)", hC, "#FDECEC", "#B91C1C"),
                ("D.  Fix by comparing hit rules, then wrap up", hD, "#E8F6EC", "#15803D")]
    ys = []
    yy = y
    for label, h, fill, tf in row_defs:
        yy_band = yy + 60
        band(label, yy_band, h, fill, tf)
        ys.append(yy_band)
        yy = yy_band + h + ROW_GAP - 30
    total_h = int(yy + 110)

    # row A
    for i, (b, c) in enumerate(zip(A, contA)):
        draw_box(svg, b, col_x(i), ys[0], W_BOX, hA, c)
    # legend strip (top) and reading tips (slot 6 of row A)
    svg.add('<g id="legend">')
    lg_y = 168
    svg.text(MARGIN, lg_y + 24, ["Legend:"], 24, weight="bold")
    items = [("code", "Coding step", "we wrote or ran code"),
             ("non", "Non-coding step", "reading, deciding, downloading, checking"),
             ("decision", "Decision point", "the question the detour answers")]
    lx = MARGIN + 120
    for kind, name, desc in items:
        st = STYLE[kind]
        svg.add(f'<rect x="{lx}" y="{lg_y}" width="50" height="36" rx="8" fill="{st["fill"]}" stroke="{st["stroke"]}" stroke-width="3"/>')
        svg.add(f'<text x="{lx + 64}" y="{lg_y + 25}" font-family="{SANS}" font-size="22" font-weight="bold" fill="#1F2937">'
                f'{escape(name)}: <tspan font-weight="normal" font-size="21" fill="#4B5563">{escape(desc)}</tspan></text>')
        lx += 64 + int((len(name) + 2) * 12.6 + len(desc) * 10.6) + 60
    svg.add(f'<path d="M{lx},{lg_y + 18} L{lx + 46},{lg_y + 18}" stroke="#374151" stroke-width="4" marker-end="url(#arrow)"/>')
    svg.text(lx + 62, lg_y + 25, ["order of steps"], 22, fill="#4B5563")
    svg.add("</g>")
    nx, ny = col_x(5), ys[0]
    svg.add('<g id="reading-tips">')
    svg.rect(nx, ny, W_BOX, hA, "#FFFFFF", "#9CA3AF", sw=2, extra='stroke-dasharray="10 8"')
    svg.text(nx + PAD, ny + 38, ["How to read this chart"], 24, weight="bold")
    tips = ["Numbers give the order the work was done.",
            "Grey monospace text under a step is the file, command or commit to open when you zoom in.",
            "Red result = a problem. Green result = a check passed.",
            "Steps 6 to 10 and 19 are expanded on the detail page."]
    ty = ny + 70
    for t in tips:
        ty = svg.text(nx + PAD, ty, wrap(t, W_BOX - 2 * PAD, 19, 0.52), 19, fill="#374151", lh=24) + 10
    svg.add("</g>")

    # row B
    for i, (b, c) in enumerate(zip(B, contB)):
        draw_box(svg, b, col_x(i), ys[1], W_BOX, hB, c)

    # row C
    draw_box(svg, C_left, col_x(0), ys[2], W_BOX, hC, contC[0])
    draw_diamond(svg, C_diamond, col_x(1), ys[2], W_BOX, hC,
                 ["Bug in our", "code, or a", "different", "definition?"])
    for i, (b, c) in enumerate(zip(C_rest, contC[1:])):
        draw_box(svg, b, col_x(2 + i), ys[2], W_BOX, hC, c)

    # row D
    draw_box(svg, D_left[0], col_x(0), ys[3], W_BOX, hD, contD[0])
    draw_box(svg, D_left[1], col_x(1), ys[3], W_BOX, hD, contD[1])
    draw_box(svg, D_right, col_x(5), ys[3], W_BOX, hD, contD[2])

    px, py = col_x(2), ys[3]
    st = STYLE["code"]
    svg.add('<g id="step-20">')
    svg.rect(px, py, panel_w, hD, st["fill"], st["stroke"])
    cx, cy = px + PAD + 18, py + PAD + 18
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="19" fill="{st["badge"]}"/>')
    svg.text(cx, cy + 8, ["20"], 22, fill="#FFFFFF", weight="bold", anchor="middle")
    svg.text(px + PAD + 48, py + PAD + 24, [panel_head["title"]], 24, weight="bold")
    ty = py + PAD + 52
    ty = svg.text(px + PAD, ty, wrap(panel_head["why"], panel_w - 2 * PAD, 20, 0.52), 20, fill="#374151", lh=26) + 8
    for i, cd in enumerate(cards):
        cxp = px + PAD + i * (card_w + 20)
        svg.add(f'<g id="option-{i + 1}">')
        svg.rect(cxp, ty, card_w, card_h, "#FFFFFF", cd["color"], sw=3, rx=12)
        svg.add(f'<rect x="{cxp}" y="{ty}" width="{card_w}" height="38" rx="12" fill="{cd["color"]}"/>')
        svg.text(cxp + 12, ty + 26, [cd["tag"].upper()], 18, fill="#FFFFFF", weight="bold")
        iy = svg.text(cxp + 12, ty + 66, [cd["name"]], 22, weight="bold", family=SANS)
        iy = svg.text(cxp + 12, iy - 4, wrap(cd["how"], card_w - 24, 18, 0.52), 18, fill="#4B5563", lh=22) + 2
        for key, tone in (("hits", "neutral"), ("pr", "neutral"), ("rc", cd["color"]), ("bd", cd["color"])):
            col = TONE["neutral"] if tone == "neutral" else tone
            iy = svg.text(cxp + 12, iy + 10, [cd[key]], 21, fill=col, weight="bold") - 2
        svg.text(cxp + 12, iy + 14, wrap(cd["note"], card_w - 24, 17, 0.52), 17, fill="#374151", lh=21)
        svg.add("</g>")
    ty += card_h + 14
    ty = svg.text(px + PAD, ty + 12, ["All three call 0 of 2 agreed non-binders (IC50 > 50 uM)."], 18, fill="#374151", weight="bold") + 4
    svg.text(px + PAD, ty + 12, ph["ref"], 16, fill="#4B5563", family=MONO, lh=21)
    svg.add("</g>")

    # arrows within rows
    def mid_y(row_y, h):
        return row_y + h / 2

    def h_arrow(x_from, x_to, y):
        svg.arrow_path(f"M{x_from + 3},{y} L{x_to - 3},{y}")

    for i in range(4):
        h_arrow(col_x(i) + W_BOX, col_x(i + 1), mid_y(ys[0], hA))
    for i in range(5):
        h_arrow(col_x(i) + W_BOX, col_x(i + 1), mid_y(ys[1], hB))
    for i in range(5):
        h_arrow(col_x(i) + W_BOX, col_x(i + 1), mid_y(ys[2], hC))
    h_arrow(col_x(0) + W_BOX, col_x(1), mid_y(ys[3], hD))
    h_arrow(col_x(1) + W_BOX, col_x(2), mid_y(ys[3], hD))
    h_arrow(col_x(4) + W_BOX, col_x(5), mid_y(ys[3], hD))

    # wrap arrows: end of one row to start of the next
    def wrap_arrow(from_col, from_y, from_h, to_y, to_h):
        x0 = col_x(from_col) + W_BOX / 2
        y0 = from_y + from_h
        y_mid = y0 + 22
        y_end = to_y + to_h / 2
        svg.arrow_path(f"M{x0},{y0 + 3} L{x0},{y_mid} L28,{y_mid} L28,{y_end} L{MARGIN - 3},{y_end}")

    wrap_arrow(4, ys[0], hA, ys[1], hB)
    wrap_arrow(5, ys[1], hB, ys[2], hC)
    wrap_arrow(5, ys[2], hC, ys[3], hD)

    foot_y = ys[3] + hD + 80
    svg.text(MARGIN, foot_y, [
        "Not resolved: how much of R3- is uninduced cells vs binders that came off during the overnight exchange; "
        "no replicates, so the noise estimate covers counting noise only."], 22, fill="#4B5563")
    svg.text(MARGIN, foot_y + 32, [
        "Numbers: results/comparison.md, README.md, data/runs.tsv in this repo.  Fixed thresholds throughout (10 reads, 2x, 3 SE; paper: freq > freq, doped >= 10 reads)."],
        22, fill="#4B5563")
    return svg.render(int(foot_y + 50))


# ---------------------------------------------------------------- detail page

def build_detail():
    svg = Svg(2600)
    width = svg.width
    svg.text(MARGIN, 80, ["Detail: from raw reads to hit calls (steps 6 to 10 and 19)"], 46, weight="bold")
    svg.text(MARGIN, 125, [
        "Counting runs once per sample (displayseq count); enrichment compares samples (displayseq enrich). "
        "Blue = code we wrote. Numbers are from our runs."], 24, fill="#4B5563")

    row1 = [
        dict(id="d-01", num="a", kind="non", title="Input: 2 FASTQ files per sample",
             why="Read 1 and read 2 of the same DNA fragment, with a quality score for every base.",
             ref=["data/raw/SRRxxxx_1.fastq.gz", "data/raw/SRRxxxx_2.fastq.gz", "displayseq/fastq.py"]),
        dict(id="d-02", num="b", kind="code", title="Merge the pair into one read",
             why="Step 6. Reads overlap in the middle, so we can check each base twice.",
             bullets=["Reverse-complement read 2, slide to find the overlap (at least 20 nt)",
                      "Bases agree: quality goes up. Disagree: higher-quality base wins; a tie becomes N",
                      "Drop the pair if no overlap or more than 10% mismatches"],
             ref=["displayseq/merge.py", "tests/test_merge.py"]),
        dict(id="d-03", num="c", kind="code", title="Find flanks, cut out the peptide",
             why="Step 7. The constant DNA on each side of the peptide is the landmark.",
             bullets=["Look for the 5' and 3' constant sequences (up to 2 mismatches each)",
                      "Keep what lies between them; reads missing a flank are dropped"],
             ref=["displayseq/extract.py", "tests/test_count.py"]),
        dict(id="d-04", num="d", kind="code", title="Filter the peptide DNA",
             why="Step 7. Keep only reads that are very likely to be the real peptide.",
             bullets=["Exactly 45 nt (15 amino acids)",
                      "Only A, C, G, T (no N)",
                      "Expected errors at most 1 (sum of 10^(-Q/10) over the bases)"],
             ref=["displayseq/extract.py"]),
        dict(id="d-05", num="e", kind="code", title="Count unique peptides",
             why="Step 8. Tally reads per unique peptide DNA sequence.",
             bullets=["Writes <run>.counts.tsv (DNA, peptide, count)",
                      "Writes <run>.stats.tsv (what happened to the reads)"],
             ref=["displayseq count", "displayseq/count.py"]),
    ]
    row2 = [
        dict(id="d-06", num="f", kind="code", title="Turn counts into frequencies",
             why="Step 9. Add a pseudocount of 0.5 so a peptide with zero reads never gives log(0).",
             bullets=["freq = (count + 0.5) / (total reads + 0.5 x number of sequences)",
                      "Each sample divided by its own total, so deeper sequencing does not matter"],
             ref=["displayseq/enrichment.py"]),
        dict(id="d-07", num="g", kind="code", title="Log2 fold changes with noise",
             why="Step 9. How many times more common after selection, on a log2 scale (+1 = 2x).",
             bullets=["pos vs unsel = R3+ / R0", "neg vs unsel = R3- / R0", "pos vs neg = R3+ / R3-",
                      "Standard error from counting noise: rare peptides are less certain"],
             ref=["displayseq enrich", "tests/test_enrichment.py"]),
        dict(id="d-08", num="h", kind="code", title="Hit rule: 3 options (--criterion)",
             why="Steps 10 and 19. Thresholds fixed in advance.",
             bullets=["background-subtracted: 10+ R3+ reads, pos vs unsel and pos vs neg both >= 1 (2x), each more than 3 SE above 0",
                      "unselected-only: 10+ R3+ reads, pos vs unsel >= 1, more than 3 SE above 0",
                      "paper-ratio: freq(positive) > freq(unselected); with --doped also doped R3 >= 10 reads; no SE filter, no negative"],
             ref=["--criterion background-subtracted | unselected-only | paper-ratio"]),
        dict(id="d-09", num="i", kind="code", title="Output and comparison",
             why="One row per sequence: counts, log2 fold changes, SEs, score, is_hit.",
             bullets=["work/enrichment.tsv: 774 hits (background-subtracted)",
                      "work/enrichment_unsel.tsv: 1,739 hits (unselected-only)",
                      "work/enrichment_paper.tsv: 2,528 hits (paper-ratio; inputs R1+, R2+, doped R3)"],
             ref=["scripts/compare_to_paper.py", "results/comparison.md"]),
    ]

    c1 = [box_content(b, W_BOX) for b in row1]
    c2 = [box_content(b, W_BOX + 0) for b in row2]
    h1 = max(c["h"] for c in c1)
    # the hit-rule box is wider and taller
    w_rule = 2 * W_BOX + GAP - 40
    c2_widths = [W_BOX, W_BOX, w_rule, W_BOX - 0]
    c2 = [box_content(b, w) for b, w in zip(row2, c2_widths)]
    h2 = max(c["h"] for c in c2)

    y1 = 235
    for label, yy, h, fill, tf in [("Counting: one sample at a time (displayseq count)", y1, h1, "#EAF2FF", "#1D4ED8"),
                                   ("Enrichment: compare samples (displayseq enrich)", y1 + h1 + 150, h2, "#EAF2FF", "#1D4ED8")]:
        svg.add(f'<rect x="{MARGIN - 28}" y="{yy - 58}" width="{width - 2 * MARGIN + 56}" height="{h + 58 + 26}" rx="22" fill="{fill}"/>')
        svg.text(MARGIN, yy - 22, [label], 28, weight="bold", fill=tf)
    y2 = y1 + h1 + 150

    for i, (b, c) in enumerate(zip(row1, c1)):
        draw_box(svg, b, col_x(i), y1, W_BOX, h1, c)
    for i in range(4):
        svg.arrow_path(f"M{col_x(i) + W_BOX + 3},{y1 + h1 / 2} L{col_x(i + 1) - 3},{y1 + h1 / 2}")

    # read-fate table in slot 6
    tx = col_x(5)
    svg.add('<g id="read-fate-table">')
    svg.rect(tx, y1, W_BOX, h1, "#FFFFFF", "#2563EB")
    svg.text(tx + PAD, y1 + 36, ["What happened to the reads"], 22, weight="bold")
    rows = [("R0", "334,970", "196,262", "58.6%", "21,488"),
            ("R3+", "287,692", "223,966", "77.8%", "18,393"),
            ("R3-", "241,221", "192,672", "79.9%", "19,114")]
    iy = y1 + 72
    for name, pairs, kept, pct, uniq in rows:
        svg.text(tx + PAD, iy, [name], 21, weight="bold")
        svg.text(tx + PAD + 60, iy, [f"{pairs} pairs in"], 19, fill="#374151")
        svg.text(tx + PAD + 60, iy + 24, [f"{kept} kept ({pct})"], 19, fill="#374151")
        svg.text(tx + PAD + 60, iy + 48, [f"{uniq} unique sequences"], 19, fill="#374151")
        iy += 88
    note = wrap("Library has 11,040 designed peptides, so many unique sequences are low-count errors. "
                "R0: 28% of pairs do not merge; in the first 20,000 pairs 85% of those are short read-throughs, not a bug.",
                W_BOX - 2 * PAD, 16, 0.52)
    svg.text(tx + PAD, iy + 6, note, 16, fill="#4B5563", lh=20)
    svg.add("</g>")
    svg.arrow_path(f"M{col_x(4) + W_BOX + 3},{y1 + h1 / 2} L{col_x(5) - 3},{y1 + h1 / 2}")

    xs = [col_x(0), col_x(1), col_x(2), col_x(4) + 40]
    for (b, c), x, w in zip(zip(row2, c2), xs, c2_widths):
        draw_box(svg, b, x, y2, w, h2, c)
    for i in range(3):
        xa = xs[i] + c2_widths[i]
        svg.arrow_path(f"M{xa + 3},{y2 + h2 / 2} L{xs[i + 1] - 3},{y2 + h2 / 2}")

    # connector from counting row to enrichment row
    x0 = col_x(5) + W_BOX / 2
    y0 = y1 + h1
    ym = y0 + 30
    svg.arrow_path(f"M{x0},{y0 + 3} L{x0},{ym} L28,{ym} L28,{y2 + h2 / 2} L{MARGIN - 3},{y2 + h2 / 2}")
    svg.text(MARGIN + 200, ym + 34, ["counts of R0, R3+, R3- (and R1+, R2+, doped R3 for the paper rule) go into enrichment"], 19, fill="#4B5563")

    foot = y2 + h2 + 90
    svg.text(MARGIN, foot, ["Defaults: 5' flank TATTGCTAGCGTTTTGGCAGCT, 3' flank GGTGGATCCGGTGGCGGAGAACAAAAATTAAT, "
                            "peptide 45 nt. Change with displayseq count --flank-5 --flank-3 --min-length --max-length."],
             20, fill="#4B5563")
    return svg.render(int(foot + 40))


def main():
    for name, builder in (("reproduction-flow-overview.svg", build_overview),
                          ("reproduction-flow-detail-counting-enrichment.svg", build_detail)):
        path = os.path.join(HERE, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(builder())
        print("wrote", path)


if __name__ == "__main__":
    main()
