"""Cut the peptide-coding DNA out of a merged read and decide whether to keep it."""

from dataclasses import dataclass

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(dna):
    """Translate DNA to a protein string ('*' is a stop codon)."""
    return "".join(CODON_TABLE[dna[i:i + 3]] for i in range(0, len(dna) - len(dna) % 3, 3))


@dataclass
class ExtractionSettings:
    """Everything that decides which merged reads are kept.

    The default flanks are the constant DNA on each side of the 15-mer peptide in the
    Huisman et al. 2022 yeast display construct (DR401 variant). Change them for
    another library.
    """

    flank_5: str = "TATTGCTAGCGTTTTGGCAGCT"
    flank_3: str = "GGTGGATCCGGTGGCGGAGAACAAAAATTAAT"
    min_length: int = 45  # peptide DNA length in nucleotides
    max_length: int = 45
    max_flank_mismatches: int = 2
    max_expected_errors: float = 1.0  # sum of per-base error probabilities in the peptide
    min_mean_quality: float = 0.0


def find_with_mismatches(sequence, anchor, max_mismatches, start=0):
    """Find the first place `anchor` occurs in `sequence` allowing a few mismatches.

    Returns the start index, or -1. Exact matches are tried first because they are fast.
    """
    exact = sequence.find(anchor, start)
    if exact != -1 or max_mismatches == 0:
        return exact
    for i in range(start, len(sequence) - len(anchor) + 1):
        mismatches = 0
        for a, b in zip(sequence[i:i + len(anchor)], anchor):
            if a != b:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        else:
            return i
    return -1


def expected_errors(scores):
    """Expected number of wrong bases given Phred scores."""
    return sum(10 ** (-score / 10) for score in scores)


def extract_peptide(merged_seq, merged_scores, settings):
    """Return the peptide DNA from a merged read, or (None, reason) if it is rejected.

    The return value is always a pair: (dna_or_None, status) where status is "ok" or
    one of: "no_flank_5", "no_flank_3", "bad_length", "non_acgt", "low_quality".
    """
    start_5 = find_with_mismatches(merged_seq, settings.flank_5, settings.max_flank_mismatches)
    if start_5 == -1:
        return None, "no_flank_5"
    peptide_start = start_5 + len(settings.flank_5)

    start_3 = find_with_mismatches(
        merged_seq, settings.flank_3, settings.max_flank_mismatches, start=peptide_start
    )
    if start_3 == -1:
        return None, "no_flank_3"

    peptide = merged_seq[peptide_start:start_3]
    if not settings.min_length <= len(peptide) <= settings.max_length or len(peptide) % 3 != 0:
        return None, "bad_length"
    if set(peptide) - set("ACGT"):
        return None, "non_acgt"

    scores = merged_scores[peptide_start:start_3]
    if expected_errors(scores) > settings.max_expected_errors:
        return None, "low_quality"
    if sum(scores) / len(scores) < settings.min_mean_quality:
        return None, "low_quality"
    return peptide, "ok"
