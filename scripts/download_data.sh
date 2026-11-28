#!/usr/bin/env bash
# Download runs listed in data/runs.tsv from ENA and verify md5 checksums.
# Usage:
#   bash scripts/download_data.sh         # core 3 runs (R0, R3+, R3-)
#   bash scripts/download_data.sh --all   # core 3 runs + 3 paper-criterion runs (R1+, R2+, doped R3)
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p data/raw
cd data/raw

BASE="https://ftp.sra.ebi.ac.uk/vol1/fastq"

# run  ENA-subdirectory
RUNS=(
  "SRR18002499 SRR180/099"
  "SRR18002482 SRR180/082"
  "SRR18002479 SRR180/079"
)

if [[ "${1:-}" == "--all" ]]; then
  RUNS+=(
    "SRR18002496 SRR180/096"
    "SRR18002489 SRR180/089"
    "SRR18002457 SRR180/057"
  )
fi

WANTED=""
for entry in "${RUNS[@]}"; do
  read -r run subdir <<<"$entry"
  WANTED="$WANTED $run"
  for mate in 1 2; do
    file="${run}_${mate}.fastq.gz"
    if [[ ! -s "$file" ]]; then
      echo "Downloading $file"
      curl -fsSL -O "$BASE/$subdir/$run/$file"
    fi
  done
done

echo "Verifying checksums against data/runs.tsv ..."
grep -v -e "^#" -e "^role" ../runs.tsv | while IFS=$'\t' read -r role run round pairs md5_1 md5_2 bytes_1 bytes_2; do
  if [[ "$WANTED" == *" $run"* ]]; then
    echo "$md5_1  ${run}_1.fastq.gz"
    echo "$md5_2  ${run}_2.fastq.gz"
  fi
done | md5sum -c -
