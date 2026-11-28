"""Helpers that build tiny synthetic FASTQ files for the tests."""

import gzip

from displayseq.extract import ExtractionSettings
from displayseq.fastq import reverse_complement

SETTINGS = ExtractionSettings()
BARCODE = "ACGTACGT"
TAIL = "CTAGAAGTTCTGTTCCAGGGGCCCGGTGGCGGGTCC"  # arbitrary constant downstream DNA
READ_LENGTH = 100


def make_fragment(peptide_dna, flank_5=None, flank_3=None):
    flank_5 = SETTINGS.flank_5 if flank_5 is None else flank_5
    flank_3 = SETTINGS.flank_3 if flank_3 is None else flank_3
    return BARCODE + flank_5 + peptide_dna + flank_3 + TAIL


def make_pair(fragment, read_length=READ_LENGTH, quality="I"):
    """Forward read = start of the fragment; reverse read = reverse complement of its end."""
    seq_1 = fragment[:read_length]
    seq_2 = reverse_complement(fragment[-read_length:])
    return (seq_1, quality * len(seq_1)), (seq_2, quality * len(seq_2))


def write_fastq_pair(path_1, path_2, pairs, gzipped=False):
    """Write [((seq1, qual1), (seq2, qual2)), ...] to two FASTQ files."""
    opener = gzip.open if gzipped else open
    with opener(path_1, "wt") as handle_1, opener(path_2, "wt") as handle_2:
        for i, ((seq_1, qual_1), (seq_2, qual_2)) in enumerate(pairs):
            handle_1.write(f"@read{i}/1\n{seq_1}\n+\n{qual_1}\n")
            handle_2.write(f"@read{i}/2\n{seq_2}\n+\n{qual_2}\n")


def mutate(sequence, position):
    """Change one base so we can simulate a sequencing error."""
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return sequence[:position] + swap[sequence[position]] + sequence[position + 1:]
