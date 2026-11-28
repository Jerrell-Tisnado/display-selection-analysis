# display-selection-analysis

A small, readable Python pipeline for analysing NGS data from **yeast display selections**:
merge paired-end reads, count unique peptides per sample, and compute per-peptide enrichment
of a selected sample against the unselected library, with the negative sort fraction as the
background control.

Version 1 is built and tested on a public dataset: BioProject
[PRJNA806475](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA806475)
(Huisman et al., *eLife* 2022, [10.7554/eLife.78589](https://doi.org/10.7554/eLife.78589)),
a yeast-displayed library of 15-mer SARS-CoV/SARS-CoV-2 peptides selected on the MHC-II allele HLA-DR401.
The paper's code and supplement were used only to check our results; none of its code was copied.

The pipeline uses only the Python standard library (3.9+). Tests need `pytest`; the paper comparison needs `openpyxl`.

## Quick start

```bash
pip install pytest openpyxl        # pytest for tests, openpyxl for the paper comparison
python -m pytest                   # run the tests (synthetic data, a fraction of a second)
bash scripts/run_pipeline.sh       # download ~140 MB, run everything, about a minute
```

Or step by step:

```bash
bash scripts/download_data.sh      # downloads FASTQs into data/raw/ and checks md5 sums

# 1. one command per sample: merge pairs, filter, count unique peptides
python -m displayseq count -1 data/raw/SRR18002499_1.fastq.gz -2 data/raw/SRR18002499_2.fastq.gz -o work/SRR18002499
python -m displayseq count -1 data/raw/SRR18002482_1.fastq.gz -2 data/raw/SRR18002482_2.fastq.gz -o work/SRR18002482
python -m displayseq count -1 data/raw/SRR18002479_1.fastq.gz -2 data/raw/SRR18002479_2.fastq.gz -o work/SRR18002479

# 2. enrichment from the three counts files
python -m displayseq enrich \
    --unselected work/SRR18002499.counts.tsv \
    --positive   work/SRR18002482.counts.tsv \
    --negative   work/SRR18002479.counts.tsv \
    -o work/enrichment.tsv
```

`python -m displayseq count --help` and `python -m displayseq enrich --help` list every option
(flank sequences, length limits, quality cutoff, hit thresholds, `--by dna` to compare exact DNA instead of peptides).
To use another library, change `--flank-5`, `--flank-3`, `--min-length` and `--max-length`.

## Data used

All three runs are paired-end Illumina MiSeq, "Peptide libraries - Undoped selection: HLA-DR401".
Accessions, sizes and md5 checksums come from the ENA filereport and are in [`data/runs.tsv`](data/runs.tsv);
`download_data.sh` verifies them (all six files matched when downloaded). FASTQ files are not committed.

| Role | Run | Sample | Read pairs | `_1.fastq.gz` md5 | `_2.fastq.gz` md5 |
|---|---|---|---:|---|---|
| unselected | SRR18002499 | Round 0 | 334,970 | `e09a560c73c1ed852a20a611f0154bf0` | `8a9194e6c93c9ea555fcc555015e3679` |
| positive | SRR18002482 | Round 3, positive sort fraction | 287,692 | `1b3d622fd0e7a8691c852291a03e51b3` | `6f6d746d78bc0246d548d15d1e9eeb34` |
| negative (background) | SRR18002479 | Round 3, negative sort fraction | 241,221 | `8c80ff03821428d26a8c2c77e49bf3e2` | `90cc090096db69ef02bef81daeb46718` |

## What the pipeline does

Code is in [`displayseq/`](displayseq); each file does one job.

1. **Merge pairs** (`merge.py`). Reverse-complement read 2, find where it overlaps read 1, and build one sequence.
   Where the reads agree the quality goes up; where they disagree the higher-quality base wins (tie = `N`).
   Pairs with no overlap, or more than 10% mismatches in the overlap, are dropped.
2. **Filter** (`extract.py`). Find the constant DNA on each side of the peptide (up to 2 mismatches allowed),
   cut out the peptide, and keep it only if: it is exactly 45 nt (15 amino acids); it has only A/C/G/T;
   and its *expected number of errors* (sum of 10^(-Q/10) over its bases) is at most 1.
3. **Count** (`count.py`). Count reads per unique peptide DNA sequence. Output: `<prefix>.counts.tsv`
   (DNA, peptide, count) and `<prefix>.stats.tsv` (what happened to the reads).
4. **Enrichment** (`enrichment.py`). For every peptide, compare read frequencies (count / total reads in that sample,
   with 0.5 added to every count so zeros are safe):

   | Column | Meaning |
   |---|---|
   | `log2_pos_vs_unsel` | positive vs unselected: how much did selection enrich it? |
   | `log2_neg_vs_unsel` | negative vs unselected: how much does it ride along without binding? |
   | `log2_pos_vs_neg` | positive vs negative: enrichment after subtracting the background |
   | `se_*` | standard error of each log2 fold change (the per-sequence noise estimate) |
   | `score` | the smaller of (`log2_pos_vs_unsel` - 3 x se) and (`log2_pos_vs_neg` - 3 x se); high only if clearly enriched over both references |
   | `is_hit` | at least 10 positive reads, both fold changes at least 2x, and `score` > 0 |

   The standard error uses counting statistics: Var(ln f) ≈ 1/count - 1/total for each sample, added across the two samples
   being compared (delta method). A peptide seen 3 times has a large error bar; one seen 300 times has a small one.
   The counts and frequencies for all three samples are in the table too. Thresholds (10 reads, 2x, 3 standard errors)
   were chosen before looking at the paper's hit list and have not been changed since.

## Results

Read fates and counts (`results/read_stats/`):

| Sample | Pairs | Kept | Unique peptide DNA sequences |
|---|---:|---:|---:|
| Round 0 (SRR18002499) | 334,970 | 196,262 (58.6%) | 21,488 |
| Round 3 positive (SRR18002482) | 287,692 | 223,966 (77.8%) | 18,393 |
| Round 3 negative (SRR18002479) | 241,221 | 192,672 (79.9%) | 19,114 |

The designed library has about 11,000 peptides, so many of the unique sequences are sequencing/PCR errors (see limitations).
The enrichment table has 34,851 peptides in total, of which **774 are called as hits**. The top 100 are in
[`results/top_hits.tsv`](results/top_hits.tsv) (the full table is written to `work/enrichment.tsv` and not committed).

## Comparison with the paper

Full numbers: [`results/comparison.md`](results/comparison.md), made by `scripts/compare_to_paper.py` from the paper's
Supplementary file 1 (sheet 1A = authors' read counts, sheet 1B = their 2,467 HLA-DR401 hit 15-mers).

**What agrees**

- Our read counts per library peptide track the authors' counts closely for the same three samples
  (Spearman 0.974 / 0.984 / 0.994 for unselected / positive / negative). We keep about 15% more reads than they do.
- Our hits are almost all theirs: 765 of our 774 hits (98.8%) are in the authors' list. All of our top 100 are, 497 of our top 500,
  and 2,176 of our top 2,467 (88.2%; no threshold involved, just rank).
- None of our hits are outside the designed library, so the 10-read minimum is enough to keep sequencing errors out of the hit list.

**What disagrees**

- We call far fewer hits: **765 of the authors' 2,467 (31%)**. Of the 1,702 we miss, 1,599 have enough reads but a fold change under 2x
  over the unselected or the negative sample, 34 are enriched but not significant, and 69 have fewer than 10 positive reads.
- The reason is mostly the background control. The missed peptides are clearly enriched over round 0
  (median log2 fold change 1.37, 89% above zero), but they are *not* enriched over the negative sort fraction
  (median log2 fold change -0.04). By comparison, the library peptides the authors did not call have a median of -3.5 over round 0.
  So the missed peptides are real round-0 enrichers that are equally abundant in the round-3 negative fraction.
  A plausible reason (not tested here) is that by round 3 the negative fraction still contains binders left over from earlier rounds,
  which makes it a strict control; the authors' list does not subtract it (their criterion is higher frequency in round 2 than round 1,
  plus at least 10 reads in the doped-library arm, which we did not analyse).
- So this is a difference in definition, not a clean error rate. The two lists are not expected to match exactly: ours uses a different
  data arm, a different control and different thresholds. We have not tuned anything to bring them closer.

## Known limitations

- **No UMIs in this dataset.** Counts are reads, not molecules, so PCR jackpots cannot be told apart from true abundance,
  and a sequencing error that survives merging becomes its own low-count "unique sequence" (the unique counts above are ~2x the library size).
  The 10-read minimum and the noise estimate limit the damage; error clustering/collapsing is not implemented.
- **The noise estimate is counting noise only.** There are no replicates, so PCR, library-prep and sorting variability are not included;
  real uncertainty is larger than the standard errors shown.
- **Only one slice of the dataset:** the undoped SARS-CoV/SARS-CoV-2 library, HLA-DR401, round 3 against round 0.
  Other alleles, rounds and libraries, the doped (stop-codon null) arm, and register/9-mer core inference are not covered.
- **Strict background control.** The negative fraction is used as given. If it contains true binders (as the comparison suggests),
  true hits are missed; `log2_pos_vs_unsel` alone is also in the table if you want a looser view.
- **Many unmerged pairs in round 0.** 28% of round-0 pairs do not merge (vs 11% in round 3 positive and 5% in round 3 negative). Relaxing the overlap mismatch limit from 10% to 40%
  rescues almost none of them (checked on 20,000 pairs), so they are not just over-strict filtering; the cause was not investigated further.
- **Reference-free.** The designed library list is not used for counting, only in the comparison. Reads with a different peptide length
  (for example the doped library's variants) are dropped by the length filter.
- The default flanks and length are specific to this construct (DR401 version); the 3' flank given is shared by the DR401/402/404 constructs.
- Pure Python and single-threaded; fine for hundreds of thousands of reads, slow for hundreds of millions.

## Repository layout

```
displayseq/    the package: fastq.py, merge.py, extract.py, count.py, enrichment.py, cli.py
tests/         unit and end-to-end tests using small synthetic FASTQ files (tests/synthetic.py builds them)
scripts/       download_data.sh, run_pipeline.sh, compare_to_paper.py
data/runs.tsv  run accessions and checksums (data/raw and data/reference are git-ignored)
results/       read statistics, top hits and the paper comparison from the v1 run
```

## Citation

Huisman BD, Dai Z, Gifford DK, Birnbaum ME. A high-throughput yeast display approach to profile pathogen proteomes for MHC-II binding.
*eLife* 2022;11:e78589. Data: BioProject PRJNA806475.
