#!/usr/bin/env bash
set -euo pipefail

MAPPING="mapping.csv"
DIR="/home/Bioinfoshare/cxlwgcna/sradata/sra_files"

# Skip the header, read each line
tail -n +2 "$MAPPING" | while IFS=, read -r run lib; do
  src1="$DIR/${run}_1.fastq"
  src2="$DIR/${run}_2.fastq"
  dst1="$DIR/${lib}_1.fastq"
  dst2="$DIR/${lib}_2.fastq"

  # Check existence before moving
  if [[ -f "$src1" ]]; then
    echo "mv -i \"$src1\" \"$dst1\""
    mv -i "$src1" "$dst1"
  else
    echo "WARNING: $src1 not found"
  fi

  if [[ -f "$src2" ]]; then
    echo "mv -i \"$src2\" "$dst2""
    mv -i "$src2" "$dst2"
  else
    echo "WARNING: $src2 not found"
  fi
done

