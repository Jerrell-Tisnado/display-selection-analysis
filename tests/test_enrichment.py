import math

import pytest

from displayseq.enrichment import (
    collapse_to_peptides, compute_enrichment, log2_ratio, read_enrichment, smoothed_frequency,
    write_enrichment,
)


def by_sequence(rows):
    return {row["sequence"]: row for row in rows}


def test_smoothed_frequency_handles_zero_counts():
    assert smoothed_frequency(0, 100, 0.5, 4) == pytest.approx(0.5 / 102)
    assert smoothed_frequency(10, 100, 0.5, 4) == pytest.approx(10.5 / 102)


def test_log2_ratio_equal_samples_is_zero():
    estimate, se = log2_ratio(50, 1000, 50, 1000, 0.5, 10)
    assert estimate == pytest.approx(0.0)
    assert se > 0


def test_standard_error_shrinks_with_more_reads():
    _, small = log2_ratio(5, 100, 5, 100, 0.5, 10)
    _, large = log2_ratio(500, 10000, 500, 10000, 0.5, 10)
    assert large < small


def test_log2_ratio_matches_hand_calculation():
    # Counts 80 of 1000 vs 20 of 1000, no pseudocount effect to speak of.
    estimate, se = log2_ratio(80, 1000, 20, 1000, 1e-9, 2)
    assert estimate == pytest.approx(2.0, abs=1e-6)
    expected_variance_ln = (1 / 80 - 1 / 1000) + (1 / 20 - 1 / 1000)
    assert se == pytest.approx(math.sqrt(expected_variance_ln) / math.log(2), rel=1e-6)


# Three samples of 1000 reads each over four sequences:
#   BINDER     enriched by selection, absent from the negative fraction
#   STICKY     enriched in positive AND equally enriched in negative (background)
#   DEPLETED   falls with selection
#   FLAT       unchanged everywhere
UNSELECTED = {"BINDER": 100, "STICKY": 100, "DEPLETED": 400, "FLAT": 400}
POSITIVE = {"BINDER": 600, "STICKY": 200, "DEPLETED": 20, "FLAT": 180}
NEGATIVE = {"BINDER": 10, "STICKY": 200, "DEPLETED": 390, "FLAT": 400}


def test_binder_is_the_top_hit_and_sticky_is_not():
    rows = compute_enrichment(UNSELECTED, POSITIVE, NEGATIVE)
    table = by_sequence(rows)
    assert rows[0]["sequence"] == "BINDER"
    assert table["BINDER"]["is_hit"]
    assert not table["STICKY"]["is_hit"]
    assert not table["DEPLETED"]["is_hit"]
    assert not table["FLAT"]["is_hit"]


def test_background_control_removes_sticky_sequences():
    table = by_sequence(compute_enrichment(UNSELECTED, POSITIVE, NEGATIVE))
    sticky = table["STICKY"]
    assert sticky["log2_pos_vs_unsel"] > 0.9  # looks enriched against round 0 alone
    assert sticky["log2_neg_vs_unsel"] > 0.9  # but the negative fraction is enriched just as much
    assert sticky["log2_pos_vs_neg"] == pytest.approx(0.0, abs=0.05)


def test_enrichment_values_for_binder():
    row = by_sequence(compute_enrichment(UNSELECTED, POSITIVE, NEGATIVE, pseudocount=1e-9))["BINDER"]
    assert row["log2_pos_vs_unsel"] == pytest.approx(math.log2(0.6 / 0.1), abs=1e-4)
    assert row["log2_pos_vs_neg"] == pytest.approx(math.log2(0.6 / 0.01), abs=1e-3)
    assert row["freq_positive"] == pytest.approx(0.6)


def test_sequence_missing_from_samples_gets_counts_of_zero():
    unselected = {"A": 500, "B": 500}
    positive = {"A": 100, "B": 100, "NEW": 800}
    negative = {"A": 500, "B": 500}
    row = by_sequence(compute_enrichment(unselected, positive, negative))["NEW"]
    assert row["count_unselected"] == 0 and row["count_negative"] == 0
    assert math.isfinite(row["log2_pos_vs_unsel"])
    assert row["log2_pos_vs_unsel"] > 5


def test_rare_sequences_have_larger_noise_and_are_not_hits():
    unselected = {"RARE": 0, "COMMON": 1000}
    positive = {"RARE": 3, "COMMON": 997}
    negative = {"RARE": 0, "COMMON": 1000}
    table = by_sequence(compute_enrichment(unselected, positive, negative, min_positive_count=1))
    assert table["RARE"]["se_pos_vs_unsel"] > 5 * table["COMMON"]["se_pos_vs_unsel"]
    assert not table["RARE"]["is_hit"]  # fold change is large but too noisy to trust


def test_min_positive_count_blocks_hits():
    unselected = {"X": 1000}
    positive = {"X": 5, "Y": 5000}
    negative = {"X": 1000}
    strict = by_sequence(compute_enrichment(unselected, positive, negative, min_positive_count=10))
    assert not strict["X"]["is_hit"]


def test_empty_sample_raises():
    with pytest.raises(ValueError):
        compute_enrichment({"A": 1}, {}, {"A": 1})


def test_collapse_to_peptides_merges_synonymous_dna():
    dna_counts = {"GCTGCT": 3, "GCCGCA": 2, "GGTGGT": 1}  # AA, AA (different codons), GG
    assert collapse_to_peptides(dna_counts) == {"AA": 5, "GG": 1}


def test_enrichment_file_roundtrip(tmp_path):
    rows = compute_enrichment(UNSELECTED, POSITIVE, NEGATIVE)
    write_enrichment(rows, tmp_path / "e.tsv")
    loaded = read_enrichment(tmp_path / "e.tsv")
    assert [row["sequence"] for row in loaded] == [row["sequence"] for row in rows]
    assert loaded[0]["is_hit"] is True
    assert loaded[0]["count_positive"] == 600
    assert loaded[0]["log2_pos_vs_neg"] == pytest.approx(rows[0]["log2_pos_vs_neg"], rel=1e-5)


def test_pos_and_neg_comparisons_are_symmetric():
    # Identical positive and negative samples must give identical fold changes vs unselected
    # and exactly zero log2_pos_vs_neg.
    table = by_sequence(compute_enrichment(UNSELECTED, POSITIVE, POSITIVE))
    for row in table.values():
        assert row["log2_pos_vs_unsel"] == pytest.approx(row["log2_neg_vs_unsel"])
        assert row["se_pos_vs_unsel"] == pytest.approx(row["se_neg_vs_unsel"])
        assert row["log2_pos_vs_neg"] == pytest.approx(0.0)


def test_unselected_only_ignores_contaminated_negative():
    # CARRYOVER is enriched 2.5x over unselected in BOTH positive and negative (like R3 flow-through);
    # background-subtracted drops it, while unselected-only calls it and still reports pos_vs_neg ~ 0.
    unsel = {"BINDER": 100, "CARRYOVER": 100, "OTHER": 800}
    pos = {"BINDER": 500, "CARRYOVER": 250, "OTHER": 250}
    neg = {"BINDER": 10, "CARRYOVER": 250, "OTHER": 740}
    bg = by_sequence(compute_enrichment(unsel, pos, neg, criterion="background-subtracted"))
    unsel_only = by_sequence(compute_enrichment(unsel, pos, neg, criterion="unselected-only"))
    assert bg["BINDER"]["is_hit"] and not bg["CARRYOVER"]["is_hit"]
    assert unsel_only["BINDER"]["is_hit"] and unsel_only["CARRYOVER"]["is_hit"]
    assert not unsel_only["OTHER"]["is_hit"]
    assert unsel_only["CARRYOVER"]["log2_pos_vs_neg"] == pytest.approx(0.0, abs=0.05)


def test_unselected_only_works_without_negative_sample():
    rows = compute_enrichment(UNSELECTED, POSITIVE, negative=None, criterion="unselected-only")
    table = by_sequence(rows)
    assert table["BINDER"]["is_hit"]
    assert math.isnan(table["BINDER"]["log2_pos_vs_neg"])


def test_paper_ratio_criterion_with_and_without_doped(tmp_path):
    # Without doped, any frequency increase (even 1-read error) is called.
    r1 = {"BINDER": 40, "WEAK": 100, "OTHER": 860}
    r2 = {"BINDER": 80, "WEAK": 110, "OTHER": 809, "ERR": 1}
    doped = {"BINDER": 50, "WEAK": 4, "OTHER": 0}

    undoped_only = by_sequence(compute_enrichment(r1, r2, criterion="paper-ratio"))
    assert undoped_only["BINDER"]["is_hit"]
    assert undoped_only["WEAK"]["is_hit"]
    assert undoped_only["ERR"]["is_hit"]  # raw ratio > 1 with no noise floor
    assert not undoped_only["OTHER"]["is_hit"]

    combined_rows = compute_enrichment(r1, r2, criterion="paper-ratio", doped=doped)
    combined = by_sequence(combined_rows)
    assert combined["BINDER"]["is_hit"]
    assert not combined["WEAK"]["is_hit"]  # count_doped = 4 < 10
    assert not combined["ERR"]["is_hit"]
    assert combined["BINDER"]["count_doped"] == 50

    write_enrichment(combined_rows, tmp_path / "paper.tsv")
    loaded = by_sequence(read_enrichment(tmp_path / "paper.tsv"))
    assert loaded["BINDER"]["count_doped"] == 50


def test_invalid_criterion_or_missing_negative_raises():
    with pytest.raises(ValueError):
        compute_enrichment(UNSELECTED, POSITIVE, negative=None, criterion="background-subtracted")
    with pytest.raises(ValueError):
        compute_enrichment(UNSELECTED, POSITIVE, NEGATIVE, criterion="unknown")

