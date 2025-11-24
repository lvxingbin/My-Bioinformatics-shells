#!/bin/bash

# 配置参数
FASTERQ_DUMP="/home/Bioinfoshare/cxlwgcna/sradata/sratoolkit.3.2.1-ubuntu64/bin/fasterq-dump.3.2.1"
SRA_DIR="/home/Bioinfoshare/cxlwgcna/sradata/sra_files"  # 下载的 .sra 文件存放目录
OUTPUT_DIR="/home/Bioinfoshare/cxlwgcna/sradata/sra_files"  # 转换后的 .fastq 文件输出目录
TEMP_DIR="/home/Bioinfoshare/cxlwgcna/sradata/sra_files/tmp"  # 临时目录
THREADS=50  # 使用的线程数

# 创建输出和临时目录（如果不存在）
mkdir -p "$OUTPUT_DIR"
mkdir -p "$TEMP_DIR"

# 检查 fasterq-dump 是否存在
if [ ! -x "$FASTERQ_DUMP" ]; then
    echo "错误：找不到 fasterq-dump 工具或没有执行权限: $FASTERQ_DUMP"
    exit 1
fi

# 逐个转换 .sra 文件
for sra_file in "$SRA_DIR"/*.sra
do
    # 获取文件名（去掉路径和扩展名）
    accession=$(basename "$sra_file" .sra)
    echo "🌀 正在处理: $accession"

    # 转换为 fastq 格式
    "$FASTERQ_DUMP" "$sra_file" \
        --split-files \
        --threads "$THREADS" \
        --temp "$TEMP_DIR" \
        -O "$OUTPUT_DIR" \
        --progress

    if [ $? -eq 0 ]; then
        echo "✅ $accession 转换完成"
    else
        echo "❌ $accession 转换失败，请检查错误信息"
    fi
done

echo "🎉 所有任务已完成！FASTQ 文件保存在: $OUTPUT_DIR"

