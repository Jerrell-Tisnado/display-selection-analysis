#!/usr/bin/env bash
# Download the three runs listed in data/runs.tsv from ENA and verify md5 checksums.
# Usage: bash scripts/download_data.sh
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

for entry in "${RUNS[@]}"; do
  read -r run subdir <<<"$entry"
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
  echo "$md5_1  ${run}_1.fastq.gz"
  echo "$md5_2  ${run}_2.fastq.gz"
done | md5sum -c -
