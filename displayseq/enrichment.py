"""Per-sequence enrichment between sorted and unselected samples.

For every sequence we compare its *frequency* (count / total reads) across samples:

    unselected  - reference sample (usually round 0, or round 1 positive for paper-ratio)
    positive    - cells/beads that bound the target in the selection round
    negative    - optional matched negative sort fraction (background control)
    doped       - optional independent doped-library round (used by paper-ratio)

Three log2 fold changes are reported when `negative` is provided:

    log2_pos_vs_unsel   positive vs unselected  (how much did selection enrich it?)
    log2_neg_vs_unsel   negative vs unselected  (how much did it ride along without binding?)
    log2_pos_vs_neg     positive vs negative    (enrichment after subtracting the background)

Three hit-calling criteria are supported, each with fixed-in-advance thresholds:

    background-subtracted  (default) positive >= 2x over BOTH unselected and negative,
                           >= 10 positive reads, and > 3 SE above zero on both comparisons.
                           Use only when `negative` is a true null/no-target background
                           (e.g. bead-only control or pre-convergence flow-through).
    unselected-only        positive >= 2x over unselected, >= 10 positive reads, and
                           > 3 SE above zero. `negative` is optional (still reported if given).
                           Preferred when no valid null negative fraction exists.
    paper-ratio            Huisman et al. (eLife 2022) criterion as written:
                           raw freq_positive > freq_unselected (no negative subtraction, no SE
                           filter), plus count_doped >= 10 if `doped` counts are supplied.

Each fold change comes with a standard error (se_*) from counting noise: a sequence seen
3 times is much less certain than one seen 3000 times. See README for the formula and limits.
"""

import csv
import math
from collections import Counter

from .extract import translate

LN2 = math.log(2)
CRITERIA = ("background-subtracted", "unselected-only", "paper-ratio")


def collapse_to_peptides(dna_counts):
    """Merge counts of DNA sequences that translate to the same peptide."""
    peptide_counts = Counter()
    for dna, count in dna_counts.items():
        peptide_counts[translate(dna)] += count
    return dict(peptide_counts)


def smoothed_frequency(count, total, pseudocount, n_sequences):
    """Frequency with a pseudocount so zero counts do not give log(0)."""
    return (count + pseudocount) / (total + pseudocount * n_sequences)


def log2_variance_of_frequency(count, total, pseudocount, n_sequences):
    """Approximate variance of log2(frequency) from counting (multinomial, delta method)."""
    variance_ln = 1.0 / (count + pseudocount) - 1.0 / (total + pseudocount * n_sequences)
    return variance_ln / LN2 ** 2


def log2_ratio(count_a, total_a, count_b, total_b, pseudocount, n_sequences):
    """log2(freq_a / freq_b) and its standard error, for two independent samples."""
    log2_a = math.log2(smoothed_frequency(count_a, total_a, pseudocount, n_sequences))
    log2_b = math.log2(smoothed_frequency(count_b, total_b, pseudocount, n_sequences))
    variance = log2_variance_of_frequency(count_a, total_a, pseudocount, n_sequences)
    variance += log2_variance_of_frequency(count_b, total_b, pseudocount, n_sequences)
    return log2_a - log2_b, math.sqrt(variance)


def compute_enrichment(
    unselected, positive, negative=None,
    pseudocount=0.5, min_positive_count=10, min_log2=1.0, z_cutoff=3.0,
    criterion="background-subtracted", doped=None, min_doped_count=10,
):
    """Compute enrichment for every sequence seen in any of the provided samples.

    `unselected`, `positive`, and optional `negative` / `doped` are dicts {sequence: count}.
    Returns a list of row dicts sorted from strongest to weakest `score`.

    See module docstring for the three `criterion` choices.
    """
    if criterion not in CRITERIA:
        raise ValueError(f"Unknown criterion {criterion!r}; choose from {CRITERIA}")
    if criterion == "background-subtracted" and negative is None:
        raise ValueError("criterion='background-subtracted' requires a negative control sample")

    total_unsel = sum(unselected.values())
    total_pos = sum(positive.values())
    total_neg = sum(negative.values()) if negative is not None else None
    if total_unsel == 0 or total_pos == 0 or (total_neg is not None and total_neg == 0):
        raise ValueError("One of the samples has zero reads after filtering")

    sequences = set(unselected) | set(positive)
    if negative is not None:
        sequences |= set(negative)
    if doped is not None:
        sequences |= set(doped)
    n_sequences = len(sequences)

    rows = []
    for sequence in sequences:
        c_unsel = unselected.get(sequence, 0)
        c_pos = positive.get(sequence, 0)
        freq_unsel = c_unsel / total_unsel
        freq_pos = c_pos / total_pos

        pos_vs_unsel, se_pos_vs_unsel = log2_ratio(
            c_pos, total_pos, c_unsel, total_unsel, pseudocount, n_sequences)

        if negative is not None:
            c_neg = negative.get(sequence, 0)
            freq_neg = c_neg / total_neg
            neg_vs_unsel, se_neg_vs_unsel = log2_ratio(
                c_neg, total_neg, c_unsel, total_unsel, pseudocount, n_sequences)
            pos_vs_neg, se_pos_vs_neg = log2_ratio(
                c_pos, total_pos, c_neg, total_neg, pseudocount, n_sequences)
        else:
            c_neg = 0
            freq_neg = float("nan")
            neg_vs_unsel = se_neg_vs_unsel = float("nan")
            pos_vs_neg = se_pos_vs_neg = float("nan")

        if criterion == "background-subtracted":
            score = min(
                pos_vs_unsel - z_cutoff * se_pos_vs_unsel,
                pos_vs_neg - z_cutoff * se_pos_vs_neg,
            )
            is_hit = (
                c_pos >= min_positive_count
                and pos_vs_unsel >= min_log2
                and pos_vs_neg >= min_log2
                and score > 0
            )
        elif criterion == "unselected-only":
            score = pos_vs_unsel - z_cutoff * se_pos_vs_unsel
            is_hit = (
                c_pos >= min_positive_count
                and pos_vs_unsel >= min_log2
                and score > 0
            )
        else:  # paper-ratio (Huisman et al. 2022)
            score = pos_vs_unsel
            is_hit = freq_pos > freq_unsel
            if doped is not None:
                is_hit = is_hit and doped.get(sequence, 0) >= min_doped_count

        row = {
            "sequence": sequence,
            "count_unselected": c_unsel,
            "count_positive": c_pos,
            "count_negative": c_neg,
            "freq_unselected": freq_unsel,
            "freq_positive": freq_pos,
            "freq_negative": freq_neg,
            "log2_pos_vs_unsel": pos_vs_unsel,
            "se_pos_vs_unsel": se_pos_vs_unsel,
            "log2_neg_vs_unsel": neg_vs_unsel,
            "se_neg_vs_unsel": se_neg_vs_unsel,
            "log2_pos_vs_neg": pos_vs_neg,
            "se_pos_vs_neg": se_pos_vs_neg,
            "score": score,
            "is_hit": is_hit,
        }
        if doped is not None:
            row["count_doped"] = doped.get(sequence, 0)
        rows.append(row)

    rows.sort(key=lambda row: (-row["score"], -row["count_positive"], row["sequence"]))
    return rows


COLUMNS = [
    "sequence", "count_unselected", "count_positive", "count_negative",
    "freq_unselected", "freq_positive", "freq_negative",
    "log2_pos_vs_unsel", "se_pos_vs_unsel", "log2_neg_vs_unsel", "se_neg_vs_unsel",
    "log2_pos_vs_neg", "se_pos_vs_neg", "score", "is_hit",
]


def write_enrichment(rows, path):
    columns = list(COLUMNS)
    if rows and "count_doped" in rows[0]:
        columns.insert(columns.index("score"), "count_doped")
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([
                f"{row[c]:.6g}" if isinstance(row[c], float) else row[c] for c in columns
            ])


def read_enrichment(path):
    """Read an enrichment TSV back into a list of dicts (numbers converted)."""
    rows = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for raw in reader:
            row = {"sequence": raw["sequence"], "is_hit": raw["is_hit"] == "True"}
            for column in reader.fieldnames:
                if column in ("sequence", "is_hit"):
                    continue
                value = float(raw[column])
                row[column] = int(value) if column.startswith("count_") else value
            rows.append(row)
    return rows
