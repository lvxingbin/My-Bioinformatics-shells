#!/bin/bash

echo $1
file_path=$1  # 接受文件路径作为参数

samtools index "$file_path" "$file_path.bai"
wait

bamCoverage --numberOfProcessors 30 -o "$file_path.bin2RPKM.bw" --normalizeUsing RPKM --binSize 2 -b "$file_path"

