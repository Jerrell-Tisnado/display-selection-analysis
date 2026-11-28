from displayseq.fastq import phred_to_chars, read_fastq, read_pairs
from displayseq.merge import merge_pair

from synthetic import make_fragment, make_pair, mutate, write_fastq_pair

PEPTIDE = "GCTGCTGCTAAACCCGGGTTTAAACCCGGGTTTAAAC"[:30] + "GAAGAAGAAGAAGAA"


def test_perfect_overlap_recovers_fragment():
    fragment = make_fragment(PEPTIDE)
    (seq_1, qual_1), (seq_2, qual_2) = make_pair(fragment)
    merged, scores = merge_pair(seq_1, qual_1, seq_2, qual_2)
    assert merged == fragment
    assert len(scores) == len(fragment)


def test_agreeing_bases_raise_quality():
    fragment = make_fragment(PEPTIDE)
    pair = make_pair(fragment, quality="5")  # Phred 20
    merged, scores = merge_pair(*pair[0], *pair[1])
    middle = len(fragment) // 2  # inside the overlap
    assert scores[middle] == 40
    assert scores[0] == 20  # first base is covered by read 1 only


def test_mismatch_resolved_by_higher_quality_base():
    fragment = make_fragment(PEPTIDE)
    (seq_1, qual_1), (seq_2, qual_2) = make_pair(fragment)
    position = 60  # inside the overlap (fragment is 143 nt, reads 100 nt)
    bad_seq_1 = mutate(seq_1, position)
    bad_qual_1 = qual_1[:position] + phred_to_chars([5]) + qual_1[position + 1:]
    merged, _ = merge_pair(bad_seq_1, bad_qual_1, seq_2, qual_2)
    assert merged == fragment  # read 2 had the better quality at that base


def test_tied_mismatch_becomes_n():
    fragment = make_fragment(PEPTIDE)
    (seq_1, qual_1), (seq_2, qual_2) = make_pair(fragment)
    merged, scores = merge_pair(mutate(seq_1, 60), qual_1, seq_2, qual_2)
    assert merged[60] == "N"
    assert scores[60] == 0


def test_no_overlap_returns_none():
    fragment = make_fragment(PEPTIDE)
    (seq_1, qual_1), _ = make_pair(fragment)
    unrelated = "ACGGTCATGCAGGCTTAACCGGTTAGCATCGATTGCAAGCTTACGATCGGATCCATGCATGGACCTTAAGGC"
    assert merge_pair(seq_1, qual_1, unrelated, "I" * len(unrelated)) is None


def test_too_many_mismatches_rejected():
    fragment = make_fragment(PEPTIDE)
    (seq_1, qual_1), (seq_2, qual_2) = make_pair(fragment)
    noisy = seq_2
    for position in range(0, len(noisy), 3):
        noisy = mutate(noisy, position)
    assert merge_pair(seq_1, qual_1, noisy, qual_2) is None


def test_read_fastq_and_pairs_roundtrip(tmp_path):
    pairs = [make_pair(make_fragment(PEPTIDE)), make_pair(make_fragment(PEPTIDE[::-1]))]
    path_1, path_2 = tmp_path / "a_1.fastq.gz", tmp_path / "a_2.fastq.gz"
    write_fastq_pair(path_1, path_2, pairs, gzipped=True)
    assert [seq for _, seq, _ in read_fastq(path_1)] == [pair[0][0] for pair in pairs]
    assert list(read_pairs(path_1, path_2)) == pairs
