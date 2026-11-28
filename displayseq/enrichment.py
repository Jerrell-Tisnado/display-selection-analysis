"""Per-sequence enrichment between sorted and unselected samples.

For every sequence we compare its *frequency* (count / total reads) in three samples:

    unselected  - the library before selection (round 0)
    positive    - cells/beads that bound the target in the selection round
    negative    - the matched negative sort fraction (the background control)

Three log2 fold changes are reported:

    log2_pos_vs_unsel   positive vs unselected  (how much did selection enrich it?)
    log2_neg_vs_unsel   negative vs unselected  (how much did it ride along without binding?)
    log2_pos_vs_neg     positive vs negative    (enrichment after subtracting the background)

Each fold change comes with a standard error (se_*) that comes from counting noise:
a sequence seen 3 times is much less certain than one seen 3000 times. See README for
the formula and its limits.
"""

import csv
import math
from collections import Counter

from .extract import translate

LN2 = math.log(2)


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
    unselected, positive, negative,
    pseudocount=0.5, min_positive_count=10, min_log2=1.0, z_cutoff=3.0,
):
    """Compute enrichment for every sequence seen in any of the three samples.

    `unselected`, `positive`, `negative` are dicts {sequence: read count}.
    Returns a list of row dicts sorted from strongest to weakest `score`.

    score = the smaller of the two "lower bounds" (estimate - z_cutoff * se) for
    positive-vs-unselected and positive-vs-negative. A sequence has a high score only if it is
    clearly enriched over both references.

    is_hit is True when the positive count is at least `min_positive_count`, both fold
    changes are at least `min_log2`, and the score is above zero.
    """
    totals = {
        "unsel": sum(unselected.values()),
        "pos": sum(positive.values()),
        "neg": sum(negative.values()),
    }
    if min(totals.values()) == 0:
        raise ValueError("One of the samples has zero reads after filtering")

    sequences = set(unselected) | set(positive) | set(negative)
    n_sequences = len(sequences)
    rows = []
    for sequence in sequences:
        c_unsel = unselected.get(sequence, 0)
        c_pos = positive.get(sequence, 0)
        c_neg = negative.get(sequence, 0)

        pos_vs_unsel, se_pos_vs_unsel = log2_ratio(
            c_pos, totals["pos"], c_unsel, totals["unsel"], pseudocount, n_sequences)
        neg_vs_unsel, se_neg_vs_unsel = log2_ratio(
            c_neg, totals["neg"], c_unsel, totals["unsel"], pseudocount, n_sequences)
        pos_vs_neg, se_pos_vs_neg = log2_ratio(
            c_pos, totals["pos"], c_neg, totals["neg"], pseudocount, n_sequences)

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
        rows.append({
            "sequence": sequence,
            "count_unselected": c_unsel,
            "count_positive": c_pos,
            "count_negative": c_neg,
            "freq_unselected": c_unsel / totals["unsel"],
            "freq_positive": c_pos / totals["pos"],
            "freq_negative": c_neg / totals["neg"],
            "log2_pos_vs_unsel": pos_vs_unsel,
            "se_pos_vs_unsel": se_pos_vs_unsel,
            "log2_neg_vs_unsel": neg_vs_unsel,
            "se_neg_vs_unsel": se_neg_vs_unsel,
            "log2_pos_vs_neg": pos_vs_neg,
            "se_pos_vs_neg": se_pos_vs_neg,
            "score": score,
            "is_hit": is_hit,
        })

    rows.sort(key=lambda row: (-row["score"], -row["count_positive"], row["sequence"]))
    return rows


COLUMNS = [
    "sequence", "count_unselected", "count_positive", "count_negative",
    "freq_unselected", "freq_positive", "freq_negative",
    "log2_pos_vs_unsel", "se_pos_vs_unsel", "log2_neg_vs_unsel", "se_neg_vs_unsel",
    "log2_pos_vs_neg", "se_pos_vs_neg", "score", "is_hit",
]


def write_enrichment(rows, path):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(COLUMNS)
        for row in rows:
            writer.writerow([
                f"{row[c]:.6g}" if isinstance(row[c], float) else row[c] for c in COLUMNS
            ])


def read_enrichment(path):
    """Read an enrichment TSV back into a list of dicts (numbers converted)."""
    rows = []
    with open(path, newline="") as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            row = {"sequence": raw["sequence"], "is_hit": raw["is_hit"] == "True"}
            for column in COLUMNS:
                if column in ("sequence", "is_hit"):
                    continue
                value = float(raw[column])
                row[column] = int(value) if column.startswith("count_") else value
            rows.append(row)
    return rows
