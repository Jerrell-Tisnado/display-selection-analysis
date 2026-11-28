#!/usr/bin/env bash
# Reproduce the v1 analysis end to end (about a minute after the download).
# Usage: bash scripts/run_pipeline.sh
set -euo pipefail
cd "$(dirname "$0")/.."

bash scripts/download_data.sh
mkdir -p work

UNSEL=SRR18002499   # round 0, unselected
POS=SRR18002482     # round 3, positive sort fraction
NEG=SRR18002479     # round 3, negative sort fraction (background control)

for run in $UNSEL $POS $NEG; do
  python3 -m displayseq count \
    -1 data/raw/${run}_1.fastq.gz -2 data/raw/${run}_2.fastq.gz -o work/$run
done

python3 -m displayseq enrich \
  --unselected work/$UNSEL.counts.tsv \
  --positive work/$POS.counts.tsv \
  --negative work/$NEG.counts.tsv \
  -o work/enrichment.tsv

# Needs `pip install openpyxl`; downloads the paper's supplement (~80 MB) on first use.
python3 scripts/compare_to_paper.py work/enrichment.tsv \
  --counts work/$UNSEL.counts.tsv work/$POS.counts.tsv work/$NEG.counts.tsv
