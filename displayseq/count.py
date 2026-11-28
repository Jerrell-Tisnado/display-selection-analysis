"""Count unique peptide sequences in one sample (one pair of FASTQ files)."""

import csv
from collections import Counter

from .extract import ExtractionSettings, extract_peptide, translate
from .fastq import read_pairs
from .merge import merge_pair

READ_FATES = (
    "pairs_total", "not_merged", "no_flank_5", "no_flank_3",
    "bad_length", "non_acgt", "low_quality", "kept",
)


def count_sample(fastq_1, fastq_2, settings=None, min_overlap=20, max_mismatch_rate=0.1, limit=None):
    """Merge, filter and count one sample.

    Returns (counts, stats): `counts` maps peptide DNA -> number of reads, `stats`
    maps each read fate (see READ_FATES) to a number of read pairs.
    """
    settings = settings or ExtractionSettings()
    counts = Counter()
    stats = dict.fromkeys(READ_FATES, 0)

    for n, ((seq_1, qual_1), (seq_2, qual_2)) in enumerate(read_pairs(fastq_1, fastq_2)):
        if limit is not None and n >= limit:
            break
        stats["pairs_total"] += 1
        merged = merge_pair(seq_1, qual_1, seq_2, qual_2, min_overlap, max_mismatch_rate)
        if merged is None:
            stats["not_merged"] += 1
            continue
        peptide_dna, status = extract_peptide(merged[0], merged[1], settings)
        if peptide_dna is None:
            stats[status] += 1
            continue
        stats["kept"] += 1
        counts[peptide_dna] += 1
    return counts, stats


def write_counts(counts, path):
    """Write a TSV with columns dna, peptide, count (most frequent first)."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["dna", "peptide", "count"])
        for dna, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
            writer.writerow([dna, translate(dna), count])


def read_counts(path):
    """Read a counts TSV written by write_counts. Returns {dna: count}."""
    with open(path, newline="") as handle:
        return {row["dna"]: int(row["count"]) for row in csv.DictReader(handle, delimiter="\t")}


def write_stats(stats, counts, path):
    """Write a small TSV summarising what happened to the reads."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for fate in READ_FATES:
            writer.writerow([fate, stats[fate]])
        writer.writerow(["unique_dna_sequences", len(counts)])
        writer.writerow(["unique_peptides", len({translate(dna) for dna in counts})])
