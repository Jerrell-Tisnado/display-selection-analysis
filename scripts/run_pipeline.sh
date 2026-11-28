#!/usr/bin/env bash
# Reproduce the v1 analysis end to end (about a minute after the download).
# Usage:
#   bash scripts/run_pipeline.sh         # core 3 runs (R0, R3+, R3-)
#   bash scripts/run_pipeline.sh --all   # also run the paper's exact criterion (R1+, R2+, doped R3)
set -euo pipefail
cd "$(dirname "$0")/.."

ALL="${1:-}"
bash scripts/download_data.sh $ALL
mkdir -p work

UNSEL=SRR18002499   # round 0, unselected
POS=SRR18002482     # round 3, positive sort fraction
NEG=SRR18002479     # round 3, negative sort fraction (round-3 column flow-through)

for run in $UNSEL $POS $NEG; do
  python3 -m displayseq count \
    -1 data/raw/${run}_1.fastq.gz -2 data/raw/${run}_2.fastq.gz -o work/$run
done

python3 -m displayseq enrich \
  --unselected work/$UNSEL.counts.tsv \
  --positive work/$POS.counts.tsv \
  --negative work/$NEG.counts.tsv \
  --criterion background-subtracted \
  -o work/enrichment.tsv

python3 -m displayseq enrich \
  --unselected work/$UNSEL.counts.tsv \
  --positive work/$POS.counts.tsv \
  --negative work/$NEG.counts.tsv \
  --criterion unselected-only \
  -o work/enrichment_unsel.tsv

EXTRA_ARGS=(--extra "unselected-only (R3+ vs R0, same thresholds):work/enrichment_unsel.tsv")

if [[ "$ALL" == "--all" ]]; then
  for run in SRR18002496 SRR18002489 SRR18002457; do
    python3 -m displayseq count \
      -1 data/raw/${run}_1.fastq.gz -2 data/raw/${run}_2.fastq.gz -o work/$run
  done
  python3 -m displayseq enrich \
    --unselected work/SRR18002496.counts.tsv \
    --positive work/SRR18002489.counts.tsv \
    --doped work/SRR18002457.counts.tsv \
    --criterion paper-ratio \
    -o work/enrichment_paper.tsv
  python3 -m displayseq enrich \
    --unselected work/$UNSEL.counts.tsv \
    --positive work/$POS.counts.tsv \
    --criterion paper-ratio \
    -o work/enrichment_paper_r3_r0.tsv
  EXTRA_ARGS+=(
    --extra "paper-ratio (R2+ > R1+ & doped R3 >= 10, exact paper rule):work/enrichment_paper.tsv"
    --extra "paper-ratio (R3+ > R0 alone, no doped arm):work/enrichment_paper_r3_r0.tsv"
  )
fi

# Needs `pip install openpyxl`; downloads the paper's supplement (~80 MB) on first use.
python3 scripts/compare_to_paper.py work/enrichment.tsv \
  --counts work/$UNSEL.counts.tsv work/$POS.counts.tsv work/$NEG.counts.tsv \
  "${EXTRA_ARGS[@]}"
