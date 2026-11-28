from displayseq.cli import main
from displayseq.enrichment import read_enrichment
from displayseq.extract import translate

from synthetic import make_fragment, make_pair, write_fastq_pair

BINDER = "GCTGCTGCTAAACCCGGGTTTAAACCCGGGTTTAAAC"[:30] + "GAAGAAGAAGAAGAA"
OTHER = "GGTCCAGAGATTGGATCTCACGTTCCAACAATGACTAAGGGTCAT"
STICKY = "AAAGAAGAGGCTTGTCTGCACCGTTTCAACGACGAGCTGGACCTG"


def write_sample(tmp_path, name, composition):
    pairs = []
    for peptide, n_reads in composition.items():
        pairs += [make_pair(make_fragment(peptide))] * n_reads
    path_1, path_2 = tmp_path / f"{name}_1.fastq.gz", tmp_path / f"{name}_2.fastq.gz"
    write_fastq_pair(path_1, path_2, pairs, gzipped=True)
    return path_1, path_2


def test_count_then_enrich_end_to_end(tmp_path):
    samples = {
        "unsel": {BINDER: 20, OTHER: 160, STICKY: 20},
        "pos": {BINDER: 150, OTHER: 20, STICKY: 30},
        "neg": {BINDER: 2, OTHER: 160, STICKY: 38},
    }
    for name, composition in samples.items():
        fastq_1, fastq_2 = write_sample(tmp_path, name, composition)
        assert main(["count", "-1", str(fastq_1), "-2", str(fastq_2), "-o", str(tmp_path / name)]) == 0
        assert (tmp_path / f"{name}.stats.tsv").exists()

    output = tmp_path / "enrichment.tsv"
    main([
        "enrich",
        "--unselected", str(tmp_path / "unsel.counts.tsv"),
        "--positive", str(tmp_path / "pos.counts.tsv"),
        "--negative", str(tmp_path / "neg.counts.tsv"),
        "-o", str(output),
        "--min-positive-count", "10",
    ])
    rows = read_enrichment(output)
    assert rows[0]["sequence"] == translate(BINDER)
    assert rows[0]["is_hit"]
    assert rows[0]["count_unselected"] == 20 and rows[0]["count_positive"] == 150
    assert sum(row["is_hit"] for row in rows) == 1

    # unselected-only runs without --negative
    unsel_out = tmp_path / "enrichment_unsel.tsv"
    main([
        "enrich",
        "--unselected", str(tmp_path / "unsel.counts.tsv"),
        "--positive", str(tmp_path / "pos.counts.tsv"),
        "--criterion", "unselected-only",
        "-o", str(unsel_out),
    ])
    unsel_rows = read_enrichment(unsel_out)
    assert unsel_rows[0]["sequence"] == translate(BINDER) and unsel_rows[0]["is_hit"]

    # paper-ratio with --doped applies Huisman et al.'s combined rule
    paper_out = tmp_path / "enrichment_paper.tsv"
    main([
        "enrich",
        "--unselected", str(tmp_path / "unsel.counts.tsv"),
        "--positive", str(tmp_path / "pos.counts.tsv"),
        "--doped", str(tmp_path / "pos.counts.tsv"),
        "--criterion", "paper-ratio",
        "-o", str(paper_out),
    ])
    paper_rows = {r["sequence"]: r for r in read_enrichment(paper_out)}
    assert paper_rows[translate(BINDER)]["is_hit"]
    assert paper_rows[translate(BINDER)]["count_doped"] == 150
    assert not paper_rows[translate(OTHER)]["is_hit"]

