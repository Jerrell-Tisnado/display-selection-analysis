"""Merge overlapping paired-end reads into one sequence.

Read 1 reads the fragment from one end, read 2 reads it from the other end.
If we reverse-complement read 2, its start lies somewhere inside read 1, so the
two reads share an overlapping stretch. We find that stretch, check the two reads
agree well enough, and build a consensus using the base qualities.
"""

from .fastq import phred_scores, reverse_complement

SEED_LENGTH = 16
MAX_PHRED = 60


def find_overlap_offset(seq_1, seq_2_rc, min_overlap=20, max_mismatch_rate=0.1):
    """Return the position in seq_1 where seq_2_rc starts, or None if no good overlap.

    We look for short "seeds" taken from seq_2_rc inside seq_1 (fast, exact string
    search), then check the full overlap and keep the candidate with fewest mismatches.
    Trying more than one seed keeps merging working when a sequencing error hits the
    first seed.
    """
    best = None  # (mismatches, offset)
    for seed_start in range(0, max(1, len(seq_2_rc) - SEED_LENGTH + 1), SEED_LENGTH):
        seed = seq_2_rc[seed_start:seed_start + SEED_LENGTH]
        if len(seed) < SEED_LENGTH:
            break
        position = seq_1.find(seed)
        while position != -1:
            offset = position - seed_start
            if offset >= 0:
                overlap = min(len(seq_1) - offset, len(seq_2_rc))
                if overlap >= min_overlap:
                    mismatches = sum(
                        1 for a, b in zip(seq_1[offset:offset + overlap], seq_2_rc[:overlap]) if a != b
                    )
                    if mismatches <= max_mismatch_rate * overlap:
                        if best is None or mismatches < best[0]:
                            best = (mismatches, offset)
            position = seq_1.find(seed, position + 1)
    return None if best is None else best[1]


def merge_pair(seq_1, qual_1, seq_2, qual_2, min_overlap=20, max_mismatch_rate=0.1):
    """Merge a read pair. Returns (merged_sequence, merged_phred_scores) or None.

    In the overlap, when both reads agree the quality goes up (errors would have to
    coincide); when they disagree we keep the base with the higher quality and lower
    the quality, or call 'N' if the qualities are tied.
    """
    seq_2_rc = reverse_complement(seq_2)
    scores_1 = phred_scores(qual_1)
    scores_2 = phred_scores(qual_2)[::-1]

    offset = find_overlap_offset(seq_1, seq_2_rc, min_overlap, max_mismatch_rate)
    if offset is None:
        return None

    merged_seq = list(seq_1[:offset])
    merged_scores = list(scores_1[:offset])
    overlap = min(len(seq_1) - offset, len(seq_2_rc))
    for i in range(overlap):
        base_1, score_1 = seq_1[offset + i], scores_1[offset + i]
        base_2, score_2 = seq_2_rc[i], scores_2[i]
        if base_1 == base_2:
            merged_seq.append(base_1)
            merged_scores.append(min(score_1 + score_2, MAX_PHRED))
        elif score_1 > score_2:
            merged_seq.append(base_1)
            merged_scores.append(score_1 - score_2)
        elif score_2 > score_1:
            merged_seq.append(base_2)
            merged_scores.append(score_2 - score_1)
        else:
            merged_seq.append("N")
            merged_scores.append(0)

    # Whatever sticks out past the overlap on either side is copied unchanged.
    merged_seq.extend(seq_1[offset + overlap:])
    merged_scores.extend(scores_1[offset + overlap:])
    merged_seq.extend(seq_2_rc[overlap:])
    merged_scores.extend(scores_2[overlap:])
    return "".join(merged_seq), merged_scores
