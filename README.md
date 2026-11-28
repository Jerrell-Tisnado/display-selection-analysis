# display-selection-analysis

A small, readable Python pipeline for analysing NGS data from **yeast display selections**:
merge paired-end reads, count unique peptides per sample, and compute per-peptide enrichment
across selection rounds.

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
bash scripts/run_pipeline.sh       # download core 3 runs (~140 MB), run analysis
bash scripts/run_pipeline.sh --all # also download R1+, R2+, doped R3 and run the paper's exact criterion
```

Or step by step:

```bash
bash scripts/download_data.sh      # downloads core FASTQs into data/raw/ and checks md5 sums

# 1. one command per sample: merge pairs, filter, count unique peptides
python -m displayseq count -1 data/raw/SRR18002499_1.fastq.gz -2 data/raw/SRR18002499_2.fastq.gz -o work/SRR18002499
python -m displayseq count -1 data/raw/SRR18002482_1.fastq.gz -2 data/raw/SRR18002482_2.fastq.gz -o work/SRR18002482
python -m displayseq count -1 data/raw/SRR18002479_1.fastq.gz -2 data/raw/SRR18002479_2.fastq.gz -o work/SRR18002479

# 2. enrichment (choose a hit-calling criterion with --criterion; see below)
python -m displayseq enrich \
    --unselected work/SRR18002499.counts.tsv \
    --positive   work/SRR18002482.counts.tsv \
    --negative   work/SRR18002479.counts.tsv \
    --criterion  background-subtracted \
    -o work/enrichment.tsv

# Without subtracting a negative fraction (recommended when no true null control exists):
python -m displayseq enrich \
    --unselected work/SRR18002499.counts.tsv \
    --positive   work/SRR18002482.counts.tsv \
    --criterion  unselected-only \
    -o work/enrichment_unsel.tsv

# Huisman et al. 2022 criterion as written (requires `download_data.sh --all`):
python -m displayseq enrich \
    --unselected work/SRR18002496.counts.tsv \
    --positive   work/SRR18002489.counts.tsv \
    --doped      work/SRR18002457.counts.tsv \
    --criterion  paper-ratio \
    -o work/enrichment_paper.tsv
```

`python -m displayseq count --help` and `python -m displayseq enrich --help` list every option
(flank sequences, length limits, quality cutoff, hit thresholds, `--by dna` to compare exact DNA instead of peptides).
To use another library, change `--flank-5`, `--flank-3`, `--min-length` and `--max-length`.

## Data used

All runs are paired-end Illumina MiSeq, HLA-DR401 SARS-CoV/SARS-CoV-2 peptide library.
Accessions, sizes and md5 checksums come from the ENA filereport and are in [`data/runs.tsv`](data/runs.tsv);
`download_data.sh` verifies them (all files matched when downloaded). FASTQ files are not committed.

| Role | Run | Sample | Read pairs | `_1.fastq.gz` md5 | `_2.fastq.gz` md5 |
|---|---|---|---:|---|---|
| unselected (core) | SRR18002499 | Undoped, Round 0 | 334,970 | `e09a560c73c1ed852a20a611f0154bf0` | `8a9194e6c93c9ea555fcc555015e3679` |
| positive (core) | SRR18002482 | Undoped, Round 3 positive | 287,692 | `1b3d622fd0e7a8691c852291a03e51b3` | `6f6d746d78bc0246d548d15d1e9eeb34` |
| negative (core) | SRR18002479 | Undoped, Round 3 negative (flow-through) | 241,221 | `8c80ff03821428d26a8c2c77e49bf3e2` | `90cc090096db69ef02bef81daeb46718` |
| paper R1+ (`--all`) | SRR18002496 | Undoped, Round 1 positive | 420,164 | `d470020cbd1495e9d586c5bd7d8dc8cc` | `862dfbcffd2d1853e9f39cdb6c6d673d` |
| paper R2+ (`--all`) | SRR18002489 | Undoped, Round 2 positive | 392,177 | `2a8f4d148030d2e6a9ba433968cedf19` | `b31e288aedd0b2e5fa30d76d43be48f2` |
| paper doped R3 (`--all`) | SRR18002457 | Doped (1:500), Round 3 | 411,577 | `9379db1478ad9527ff506fb5776e0b93` | `06469f083a5b1aa6222d116fa496913f` |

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
   | `log2_neg_vs_unsel` | negative vs unselected: how much did it enrich in the negative fraction? |
   | `log2_pos_vs_neg` | positive vs negative: enrichment after subtracting the negative fraction |
   | `se_*` | standard error of each log2 fold change (counting noise, delta method: Var(ln f) ≈ 1/count - 1/total) |
   | `score` | ranking score for the chosen `--criterion` |
   | `is_hit` | hit call under the chosen `--criterion` |

   Three separate, fixed-threshold criteria are provided (`--criterion`):

   | Criterion | Definition (fixed defaults) | When to use it |
   |---|---|---|
   | `background-subtracted` (default) | `count_pos >= 10`, `log2_pos_vs_unsel >= 1`, `log2_pos_vs_neg >= 1`, both > 3 SE above 0 | When `--negative` is a **true null** background (bead-only/no-target sort, or pre-convergence Round 1 flow-through). Do **not** use with a post-convergence late-round flow-through. |
   | `unselected-only` | `count_pos >= 10`, `log2_pos_vs_unsel >= 1`, `log2_pos_vs_unsel - 3*SE > 0` (`--negative` optional, reported as diagnostic if given) | Single-arm selections without a true null negative control (including this dataset's R0 + R3+ slice). |
   | `paper-ratio` | Huisman et al. 2022 as written: `freq_pos > freq_unsel`, plus `count_doped >= 10` if `--doped` is passed (no negative subtraction, no SE floor) | Reproducing the paper's two-arm (undoped R1+→R2+ and doped R3) criterion. Do **not** use undoped alone without a designed-library filter or noise floor, because 1-read sequencing errors pass `freq > 0`. |

   All thresholds (10 reads, 2x, 3 SE; or the paper's exact `freq > freq` and `count_doped >= 10`) are fixed in advance and were not tuned to match the paper.

## Results

Read fates and counts (`results/read_stats/`):

| Sample | Pairs | Kept | Unique peptide DNA sequences |
|---|---:|---:|---:|
| Round 0 (SRR18002499) | 334,970 | 196,262 (58.6%) | 21,488 |
| Round 3 positive (SRR18002482) | 287,692 | 223,966 (77.8%) | 18,393 |
| Round 3 negative (SRR18002479) | 241,221 | 192,672 (79.9%) | 19,114 |

The designed library has 11,040 peptides, so many of the unique sequences are low-count sequencing/PCR errors (see limitations).
The top 100 hits from the v1 `background-subtracted` table are in [`results/top_hits.tsv`](results/top_hits.tsv).

## Comparison with the paper

Full numbers: [`results/comparison.md`](results/comparison.md), generated by `scripts/compare_to_paper.py` against
Supplementary file 1 (sheet 1A = authors' read counts, sheet 1B = their 2,467 HLA-DR401 hit 15-mers).

**What agrees**

- Our per-peptide read counts match the authors' counts closely for the same three samples
  (Spearman 0.974 / 0.984 / 0.994 for R0 / R3+ / R3-). We keep ~15% more reads because we allow up to 2 mismatches in the flanking anchors instead of exact string matching.
- Running the paper's exact criterion (`--criterion paper-ratio` on our own FASTQ counts of R1+, R2+ and doped R3) recovers **2,395 of the paper's 2,467 hits (97.1% recall, 94.7% precision)**, confirming our merging, filtering and counting have no systematic bugs.

**Why `background-subtracted` on Round 3 misses 1,599 of the paper's hits**

In Huisman et al. 2022, the `"negative"` sample (`post-R3 - negative`) is **not** a no-target or bead-only negative control — it is the **column flow-through ("not enriched") of Round 3**, and the paper does not use any negative fraction in hit calling. Because Round 3 starts from the already-converged Round 2 positive pool (74.1% of reads are already binders; 74.1% Myc+ by flow), uninduced cells of binder clones and moderate-off-rate binders that dissociate during overnight HLA-DM exchange flow through into `R3-`:

- **57.1%** of all designed-library reads in `R3-` belong to the paper's 2,467 binders (vs 23.2% in R0 and only **8.9%** in Round 1 flow-through `R1-`). `R3-` correlates positively with `R1+` (r = +0.875), `R2+` (r = +0.813), `R3+` (r = +0.664), and independent doped `dR3` (r = +0.690), whereas `R1-` is negatively correlated with `R1+` (r = -0.266) and `dR3` (r = -0.370).
- The 1,599 missed hits are **well-sampled, allele-specific true binders**, not non-binders or bead-sticking artifacts:
  - Median counts in our data: `R0 = 18`, `R3+ = 49`, `R3- = 47` (`pos/R0` median `+1.39`, `neg/R0` median `+1.43`, `pos/neg` median `-0.03`).
  - **90.7%** were depleted in `R1-` vs `R0` (median log2 `-1.12`), **84.4%** have a canonical hydrophobic DR401 P1 anchor, and **86.4%** survive to ≥10 reads in independent doped Round 4.
  - Among the 768 missed hits specific to DR401 (not hits on DR402 or DR404), median `R3-` is **39** on DR401 vs **7** on DR402 and **14** on DR404 (ruling out non-specific bead/anti-AF647 binding).
  - Of the 14 Spike peptides biochemically validated as DR401 binders by fluorescence polarization (Table 2, IC50 14.4 nM–18.5 µM), subtracting `R3-` drops **5 of 14** — including the highest-affinity yeast-enriched binder `TMYICGDSTECSNLL` (**IC50 = 14.4 nM**, `R0=20, R3+=83, R3-=72`, `pos/neg=0.00`) and `AAEIRASANLAATKM` (**105.4 nM**, `pos/neg=-0.66`).

**Side-by-side comparison on our FASTQ counts**

| Criterion | Total hits | In designed library | Overlap with paper 1B (2,467) | Precision vs 1B | Recall vs 1B | Table 2 FP binders (of 14) |
|---|---:|---:|---:|---:|---:|---:|
| `background-subtracted` (R3+ vs R0 & R3-) | 774 | 774 | 765 | 98.8% | 31.0% | 9 / 14 |
| `unselected-only` (R3+ vs R0, same thresholds) | 1,739 | 1,739 | 1,674 | 96.3% | 67.9% | 13 / 14 |
| `paper-ratio` (R2+ > R1+ & doped R3 >= 10) | 2,528 | 2,488 | 2,395 | 94.7% | 97.1% | 14 / 14 |
| `paper-ratio` (R3+ > R0 alone, no doped arm) | 11,162 | 2,719 | 2,274 | 20.4% | 92.2% | 14 / 14 |

**Which criterion is most defensible for binder discovery?**

- **With a true null negative control** (bead-only/no-target sort, or pre-convergence R1 flow-through): `background-subtracted`, because it controls both starting skew and non-specific stickiness while enforcing a counting-noise floor.
- **On this dataset's undoped R0 + R3+ slice alone** (no valid null negative, no doped arm): `unselected-only` is far more defensible than either subtracting the binder-rich `R3-` (which discards 69% of binders including 14 nM hits) or using raw `freq > freq` without a noise floor (which produces 8,443 sequencing-error false positives).
- **With Huisman et al.'s full two-arm design** (undoped R1+→R2+ plus 500:1 doped R3): `paper-ratio --doped` is the most comprehensive criterion (97.1% recall, 14/14 FP binders), because the doped stop-codon arm supplies an orthogonal competition control without the late-round flow-through artifact.

## Known limitations

- **No UMIs in this dataset.** Counts are reads, not molecules, so PCR jackpots cannot be told apart from true abundance,
  and a sequencing error that survives merging becomes its own low-count "unique sequence" (unique counts are ~1.7–1.9x the library size).
  The 10-read minimum and noise estimate keep errors out of `background-subtracted` and `unselected-only` hits (0 out-of-library hits); error clustering is not implemented.
- **The noise estimate is counting noise only.** There are no replicates, so PCR, library-prep and sorting variability are not included;
  real uncertainty is larger than the standard errors shown.
- **Unmerged pairs in Round 0 (28%).** Inspection of the first 20,000 pairs shows 85% of unmerged R0 pairs (4,777 of 5,646) are short-amplicon read-throughs where Read 2 enters the 5' Illumina adapter — mostly the Myc-less splice variant (`GGTGGATCCGGTGGCGGGTCCGGCGGT`, 4,112 pairs) that is purged in later rounds and would fail `flank_3` extraction anyway. Only ~1.5% of reads with valid flanks fail to merge (due to low-quality R2 tails).
- **Reference-free.** The designed library list is not used for counting, only in the comparison. Reads with a different peptide length (such as the 39-nt doped stop-codon nulls) are dropped by the 45-nt length filter.
- The default flanks and length are specific to this construct (DR401 version); the 3' flank is shared by DR401/402/404.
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
