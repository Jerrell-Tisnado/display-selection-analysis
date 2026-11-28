#!/usr/bin/env python3
"""Compare our enrichment results with the data published by Huisman et al. 2022.

Reads Supplementary file 1 from the paper (downloaded automatically, ~80 MB, not committed):
  - sheet 1A: the authors' per-peptide read counts for each sample
  - sheet 1B: the 15-mers the authors called as HLA-DR401 hits (enriched in both their
              doped and undoped selections)

and writes a short Markdown report. Nothing here changes how our hits are called: the
thresholds are the defaults of `displayseq enrich`, fixed before this comparison was run.

Usage:
    python scripts/compare_to_paper.py work/enrichment.tsv \
        --counts work/SRR18002499.counts.tsv work/SRR18002482.counts.tsv work/SRR18002479.counts.tsv \
        --extra "unselected-only (R3+ vs R0):work/enrichment_unsel.tsv" \
        --extra "paper-ratio (R2+ > R1+ & doped R3 >= 10):work/enrichment_paper.tsv" \
        --report results/comparison.md --top-hits results/top_hits.tsv
"""

import argparse
import math
import os
import sys
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from displayseq.count import read_counts  # noqa: E402
from displayseq.enrichment import collapse_to_peptides, read_enrichment  # noqa: E402

SUPP_URL = "https://cdn.elifesciences.org/articles/78589/elife-78589-supp1-v2.xlsx"
SUPP_PATH = "data/reference/elife-78589-supp1-v2.xlsx"

# Column names in sheet 1A for the three samples we analysed (DR401, undoped library).
PAPER_COLUMNS = [
    "count_ undoped-401 R0 (undoped)",
    "count_ undoped-401 post-R3 - positive ",
    "count_ undoped-401 post-R3 - negative ",
]


def load_paper_data(path):
    import openpyxl  # imported here so the rest of the package needs no dependencies

    workbook = openpyxl.load_workbook(path, read_only=True)

    rows = workbook["1A-SARS-CoV-2+SARS-CoV"].iter_rows(values_only=True)
    header = list(next(rows))
    wanted = {"name": header.index("name"), "doped_match": header.index("doped_match")}
    for column in PAPER_COLUMNS:
        wanted[column] = header.index(column)
    paper_counts = {}  # peptide -> [R0, pos, neg]; only designed library peptides (not doped nulls)
    for row in rows:
        name = row[wanted["name"]]
        if not name or row[wanted["doped_match"]] == "match":
            continue
        values = [row[wanted[column]] or 0 for column in PAPER_COLUMNS]
        paper_counts[name] = [int(value) for value in values]

    rows = workbook["1B-InferredRegisters"].iter_rows(values_only=True)
    next(rows)
    next(rows)
    dr401_hits = {row[0] for row in rows if row[0]}
    return paper_counts, dr401_hits


def ranks(values):
    """Average ranks (ties share the mean rank), used for Spearman correlation."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            result[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return result


def pearson(x, y):
    mean_x, mean_y = sum(x) / len(x), sum(y) / len(y)
    cov = sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y))
    var_x = sum((a - mean_x) ** 2 for a in x)
    var_y = sum((b - mean_y) ** 2 for b in y)
    return cov / math.sqrt(var_x * var_y)


def spearman(x, y):
    return pearson(ranks(x), ranks(y))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("enrichment", help="Primary enrichment TSV from `displayseq enrich` (peptide level)")
    parser.add_argument("--counts", nargs=3, required=True, metavar=("UNSEL", "POS", "NEG"),
                        help="Our three counts.tsv files, in the order unselected, positive, negative")
    parser.add_argument("--extra", action="append", default=[], metavar="LABEL:PATH",
                        help="Additional enrichment TSVs to compare side by side (repeatable)")
    parser.add_argument("--paper-xlsx", default=SUPP_PATH)
    parser.add_argument("--report", default="results/comparison.md")
    parser.add_argument("--top-hits", default="results/top_hits.tsv")
    parser.add_argument("--top-n", type=int, default=100, help="How many top hits to write out")
    args = parser.parse_args()

    if not os.path.exists(args.paper_xlsx):
        os.makedirs(os.path.dirname(args.paper_xlsx), exist_ok=True)
        print(f"Downloading {SUPP_URL}")
        urllib.request.urlretrieve(SUPP_URL, args.paper_xlsx)

    paper_counts, paper_hits = load_paper_data(args.paper_xlsx)
    library = set(paper_counts)
    rows = read_enrichment(args.enrichment)
    ours = {row["sequence"]: row for row in rows}
    our_hits = [row["sequence"] for row in rows if row["is_hit"]]
    our_hit_set = set(our_hits)

    lines = ["# Comparison with Huisman et al. 2022 (HLA-DR401, SARS-CoV/SARS-CoV-2 library)", ""]

    # 1. Do our raw counts agree with the authors' counts for the same samples?
    lines += ["## 1. Read counts per library peptide: ours vs the authors'", "",
              "| Sample | Our reads (library peptides) | Authors' reads | Spearman | Pearson (log10 count+1) |",
              "|---|---:|---:|---:|---:|"]
    names = ["R0 unselected", "R3 positive", "R3 negative"]
    peptides = sorted(library)
    for index, (name, counts_path) in enumerate(zip(names, args.counts)):
        our_counts = collapse_to_peptides(read_counts(counts_path))
        x = [our_counts.get(peptide, 0) for peptide in peptides]
        y = [paper_counts[peptide][index] for peptide in peptides]
        lines.append(
            f"| {name} | {sum(x):,} | {sum(y):,} | {spearman(x, y):.3f} | "
            f"{pearson([math.log10(v + 1) for v in x], [math.log10(v + 1) for v in y]):.3f} |")
    lines.append("")

    # 2. Hit overlap (primary background-subtracted table)
    overlap = our_hit_set & paper_hits
    in_library = [s for s in our_hits if s in library]
    top_n = len(paper_hits)
    top_ours = set(row["sequence"] for row in rows[:top_n])
    lines += [
        "## 2. Hit overlap (`background-subtracted` on R0 / R3+ / R3-)", "",
        f"- Authors' DR401 hit list (sheet 1B): **{len(paper_hits):,}** 15-mers "
        f"({len(paper_hits & library):,} of them are in the designed-library table, sheet 1A).",
        f"- Our hits (`is_hit`): **{len(our_hits):,}** peptides, of which {len(in_library):,} are designed library "
        f"15-mers and {len(our_hits) - len(in_library):,} are not (likely sequencing errors or out-of-design sequences).",
        f"- In both lists: **{len(overlap):,}**. "
        f"Fraction of our hits that the authors also call: **{len(overlap) / max(1, len(our_hits)):.1%}**. "
        f"Fraction of the authors' hits that we call: **{len(overlap) / len(paper_hits):.1%}**.",
        f"- Top {top_n:,} by our score (same size as the authors' list): "
        f"{len(top_ours & paper_hits):,} shared ({len(top_ours & paper_hits) / top_n:.1%}).",
    ]
    for n in (10, 50, 100, 500):
        top = [row["sequence"] for row in rows[:n]]
        lines.append(f"- Top {n} by our score: {sum(s in paper_hits for s in top)} are authors' hits.")
    lines.append("")

    # 3. Why did we miss some of the authors' hits?
    missed = [peptide for peptide in paper_hits if peptide not in our_hit_set]
    reasons = {"not seen in our positive sample (<10 reads)": 0,
               "enough reads, fold change below 2x over R3- only (pos/R0 >= 2x)": 0,
               "enough reads, fold change below 2x over both R0 and R3-": 0,
               "enough reads, fold change below 2x over R0 only (pos/R3- >= 2x)": 0,
               "enough reads and fold change, but not significant (score <= 0)": 0,
               "peptide absent from our data": 0}
    for peptide in missed:
        row = ours.get(peptide)
        if row is None:
            reasons["peptide absent from our data"] += 1
        elif row["count_positive"] < 10:
            reasons["not seen in our positive sample (<10 reads)"] += 1
        elif row["log2_pos_vs_unsel"] >= 1 and row["log2_pos_vs_neg"] < 1:
            reasons["enough reads, fold change below 2x over R3- only (pos/R0 >= 2x)"] += 1
        elif row["log2_pos_vs_unsel"] < 1 and row["log2_pos_vs_neg"] < 1:
            reasons["enough reads, fold change below 2x over both R0 and R3-"] += 1
        elif row["log2_pos_vs_unsel"] < 1 and row["log2_pos_vs_neg"] >= 1:
            reasons["enough reads, fold change below 2x over R0 only (pos/R3- >= 2x)"] += 1
        else:
            reasons["enough reads and fold change, but not significant (score <= 0)"] += 1
    lines += ["## 3. Authors' hits that `background-subtracted` did not call", "",
              f"{len(missed):,} authors' hits are not in our hit list:", ""]
    lines += [f"- {count:,}: {reason}" for reason, count in reasons.items()]
    lines.append("")

    # 4. Where do our extra hits come from?
    ours_only = [s for s in our_hits if s not in paper_hits]
    lines += ["## 4. Our hits that are not in the authors' list", "",
              f"{len(ours_only):,} of our hits are not in the authors' list: "
              f"{sum(s in library for s in ours_only):,} are designed library peptides and "
              f"{sum(s not in library for s in ours_only):,} are not in the designed library.", ""]

    # 5. Side-by-side comparison across criteria (all run on our own FASTQ counts)
    if args.extra:
        lines += [
            "## 5. Side-by-side comparison of criteria on our FASTQ counts", "",
            "| Criterion | Total hits | In designed library | Overlap with paper 1B (2,467) | Precision vs 1B | Recall vs 1B |",
            "|---|---:|---:|---:|---:|---:|",
        ]
        entries = [("background-subtracted (R3+ vs R0 & R3-)", our_hit_set)]
        for item in args.extra:
            label, path = item.split(":", 1)
            extra_hits = {row["sequence"] for row in read_enrichment(path) if row["is_hit"]}
            entries.append((label, extra_hits))
        for label, hit_set in entries:
            ov = len(hit_set & paper_hits)
            in_lib = len(hit_set & library)
            lines.append(
                f"| {label} | {len(hit_set):,} | {in_lib:,} | {ov:,} | "
                f"{ov / max(1, len(hit_set)):.1%} | {ov / len(paper_hits):.1%} |"
            )
        lines.append("")

    os.makedirs(os.path.dirname(args.report) or ".", exist_ok=True)
    with open(args.report, "w") as handle:
        handle.write("\n".join(lines) + "\n")

    with open(args.top_hits, "w") as handle:
        handle.write("rank\tpeptide\tcount_unselected\tcount_positive\tcount_negative\t"
                     "log2_pos_vs_unsel\tse_pos_vs_unsel\tlog2_pos_vs_neg\tse_pos_vs_neg\tscore\t"
                     "in_designed_library\tin_paper_hit_list\n")
        for rank, row in enumerate(rows[:args.top_n], start=1):
            handle.write(
                f"{rank}\t{row['sequence']}\t{row['count_unselected']}\t{row['count_positive']}\t"
                f"{row['count_negative']}\t{row['log2_pos_vs_unsel']:.3f}\t{row['se_pos_vs_unsel']:.3f}\t"
                f"{row['log2_pos_vs_neg']:.3f}\t{row['se_pos_vs_neg']:.3f}\t{row['score']:.3f}\t"
                f"{row['sequence'] in library}\t{row['sequence'] in paper_hits}\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
