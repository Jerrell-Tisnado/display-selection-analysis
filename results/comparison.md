# Comparison with Huisman et al. 2022 (HLA-DR401, SARS-CoV/SARS-CoV-2 library)

## 1. Read counts per library peptide: ours vs the authors'

| Sample | Our reads (library peptides) | Authors' reads | Spearman | Pearson (log10 count+1) |
|---|---:|---:|---:|---:|
| R0 unselected | 187,410 | 162,751 | 0.974 | 0.980 |
| R3 positive | 213,845 | 184,100 | 0.984 | 0.993 |
| R3 negative | 183,893 | 160,533 | 0.994 | 0.993 |

## 2. Hit overlap

- Authors' DR401 hit list (sheet 1B): **2,467** 15-mers (2,467 of them are in the designed-library table, sheet 1A).
- Our hits (`is_hit`): **774** peptides, of which 774 are designed library 15-mers and 0 are not (likely sequencing errors or out-of-design sequences).
- In both lists: **765**. Fraction of our hits that the authors also call: **98.8%**. Fraction of the authors' hits that we call: **31.0%**.
- Top 2,467 by our score (same size as the authors' list): 2,176 shared (88.2%).
- Top 10 by our score: 10 are authors' hits.
- Top 50 by our score: 50 are authors' hits.
- Top 100 by our score: 100 are authors' hits.
- Top 500 by our score: 497 are authors' hits.

## 3. Authors' hits that we did not call

1,702 authors' hits are not in our hit list:

- 69: not seen in our positive sample (<10 reads)
- 1,599: enough reads, fold change below 2x over unselected or negative
- 34: enough reads and fold change, but not significant (score <= 0)
- 0: peptide absent from our data

## 4. Our hits that are not in the authors' list

9 of our hits are not in the authors' list: 9 are designed library peptides and 0 are not in the designed library.

