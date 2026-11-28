"""Reading FASTQ files and small DNA helpers."""

import gzip
from itertools import zip_longest

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def phred_scores(quality_string):
    """Convert a FASTQ quality string (Phred+33) into a list of integers."""
    return [ord(char) - 33 for char in quality_string]


def phred_to_chars(scores):
    return "".join(chr(score + 33) for score in scores)


def open_text(path):
    """Open a plain or .gz file for reading text."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def read_fastq(path):
    """Yield (name, sequence, quality) for every record in a FASTQ file."""
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip()
            handle.readline()  # the "+" line
            quality = handle.readline().strip()
            if not quality and sequence:
                raise ValueError(f"Truncated FASTQ record in {path}")
            yield header[1:].strip(), sequence, quality


def read_pairs(path_1, path_2):
    """Yield ((seq1, qual1), (seq2, qual2)) for matching records of two FASTQ files."""
    for rec_1, rec_2 in zip_longest(read_fastq(path_1), read_fastq(path_2)):
        if rec_1 is None or rec_2 is None:
            raise ValueError("Forward and reverse FASTQ files have different numbers of reads")
        yield (rec_1[1], rec_1[2]), (rec_2[1], rec_2[2])
