import pytest

from displayseq.count import count_sample, read_counts, write_counts, write_stats
from displayseq.extract import ExtractionSettings, extract_peptide, translate

from synthetic import SETTINGS, make_fragment, make_pair, mutate, write_fastq_pair

PEPTIDE_A = "AAAGAAGAGGCTTGTCTGCACCGTTTCAACGACGAGCTGGACCTG"[:45]
PEPTIDE_B = "GGTCCAGAGATTGGATCTCACGTTCCAACAATGACTAAGGGTCAT"[:45]


def build_files(tmp_path, pairs):
    path_1, path_2 = tmp_path / "s_1.fastq", tmp_path / "s_2.fastq"
    write_fastq_pair(path_1, path_2, pairs)
    return path_1, path_2


def test_translate():
    assert translate("ATGGCTTAA") == "MA*"
    assert translate("GGTGGATCC") == "GGS"


def test_counts_unique_sequences(tmp_path):
    pairs = [make_pair(make_fragment(PEPTIDE_A))] * 3 + [make_pair(make_fragment(PEPTIDE_B))] * 2
    counts, stats = count_sample(*build_files(tmp_path, pairs))
    assert counts == {PEPTIDE_A: 3, PEPTIDE_B: 2}
    assert stats["pairs_total"] == 5
    assert stats["kept"] == 5


def test_low_quality_reads_are_dropped(tmp_path):
    good = make_pair(make_fragment(PEPTIDE_A))
    bad = make_pair(make_fragment(PEPTIDE_B), quality="(")  # Phred 7 everywhere
    counts, stats = count_sample(*build_files(tmp_path, [good, bad]))
    assert counts == {PEPTIDE_A: 1}
    assert stats["low_quality"] == 1


def test_wrong_length_reads_are_dropped(tmp_path):
    too_short = make_pair(make_fragment(PEPTIDE_A[:42]))
    too_long = make_pair(make_fragment(PEPTIDE_A + "GGT"))
    good = make_pair(make_fragment(PEPTIDE_A))
    counts, stats = count_sample(*build_files(tmp_path, [too_short, too_long, good]))
    assert counts == {PEPTIDE_A: 1}
    assert stats["bad_length"] == 2


def test_length_range_can_be_widened(tmp_path):
    pairs = [make_pair(make_fragment(PEPTIDE_A[:42])), make_pair(make_fragment(PEPTIDE_A))]
    settings = ExtractionSettings(min_length=42, max_length=45)
    counts, _ = count_sample(*build_files(tmp_path, pairs), settings=settings)
    assert counts == {PEPTIDE_A[:42]: 1, PEPTIDE_A: 1}


def test_missing_flank_and_unmergeable_pairs(tmp_path):
    no_flank = make_pair(make_fragment(PEPTIDE_A, flank_5="GGGGGGGGGGGGGGGGGGGGGG"))
    unrelated = ("ACGGTCATGCAGGCTTAACCGGTTAGCATCGATTGCAAGCTTACGATCGGATCCATGCATGGACCTTAAGGC",) * 2
    unmergeable = ((unrelated[0], "I" * len(unrelated[0])), (unrelated[1][::-1], "I" * len(unrelated[1])))
    counts, stats = count_sample(*build_files(tmp_path, [no_flank, unmergeable]))
    assert counts == {}
    assert stats["no_flank_5"] == 1
    assert stats["not_merged"] == 1


def test_flank_mismatch_tolerance():
    fragment = make_fragment(PEPTIDE_A)
    flank_start = fragment.index(SETTINGS.flank_5)
    damaged = mutate(mutate(fragment, flank_start + 2), flank_start + 10)
    scores = [40] * len(damaged)
    assert extract_peptide(damaged, scores, SETTINGS) == (PEPTIDE_A, "ok")
    strict = ExtractionSettings(max_flank_mismatches=0)
    assert extract_peptide(damaged, scores, strict) == (None, "no_flank_5")


def test_n_in_peptide_is_rejected():
    fragment = make_fragment(PEPTIDE_A)
    start = fragment.index(PEPTIDE_A)
    with_n = fragment[:start + 5] + "N" + fragment[start + 6:]
    assert extract_peptide(with_n, [40] * len(with_n), SETTINGS) == (None, "non_acgt")


def test_sequencing_error_creates_separate_low_count_sequence(tmp_path):
    # An error that both reads report with high quality cannot be corrected by merging,
    # so it shows up as its own unique sequence. There are no UMIs to collapse it.
    fragment = make_fragment(PEPTIDE_A)
    error_position = fragment.index(PEPTIDE_A) + 4
    pairs = [make_pair(fragment)] * 4 + [make_pair(mutate(fragment, error_position))]
    counts, _ = count_sample(*build_files(tmp_path, pairs))
    assert sorted(counts.values()) == [1, 4]


def test_counts_and_stats_files_roundtrip(tmp_path):
    counts = {PEPTIDE_A: 5, PEPTIDE_B: 2}
    write_counts(counts, tmp_path / "c.tsv")
    assert read_counts(tmp_path / "c.tsv") == counts
    first_line = (tmp_path / "c.tsv").read_text().splitlines()[1]
    assert first_line.split("\t") == [PEPTIDE_A, translate(PEPTIDE_A), "5"]
    write_stats({"pairs_total": 7, "not_merged": 0, "no_flank_5": 0, "no_flank_3": 0,
                 "bad_length": 0, "non_acgt": 0, "low_quality": 0, "kept": 7}, counts, tmp_path / "s.tsv")
    assert "unique_dna_sequences\t2" in (tmp_path / "s.tsv").read_text()


def test_limit_option(tmp_path):
    pairs = [make_pair(make_fragment(PEPTIDE_A))] * 5
    counts, stats = count_sample(*build_files(tmp_path, pairs), limit=2)
    assert stats["pairs_total"] == 2
    assert counts == {PEPTIDE_A: 2}


@pytest.mark.parametrize("quality,expected_kept", [("I", 1), ("+", 0)])
def test_expected_error_threshold(tmp_path, quality, expected_kept):
    # 45 bases at Phred 10 (char '+') give ~4.5 expected errors; at Phred 40 only ~0.005.
    pair = make_pair(make_fragment(PEPTIDE_A), quality=quality)
    _, stats = count_sample(*build_files(tmp_path, [pair]))
    assert stats["kept"] == expected_kept
