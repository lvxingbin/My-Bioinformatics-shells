# Snakefile for Hi-C Analysis

import os
import yaml

# 加载配置文件
configfile: "config.yaml"

# 获取样本列表
SAMPLES = list(config["samples"].keys())

rule all:
    input:
        expand("hic/{sample}_contact_matrix.h5", sample=SAMPLES)

##########################################
# Step 1: 预处理和修剪 (Trim Galore)
##########################################

rule trim:
    input:
        r1 = lambda wc: config["samples"][wc.sample]["r1"],
        r2 = lambda wc: config["samples"][wc.sample]["r2"]
    output:
        r1 = "trimmed/{sample}_R1_trimmed.fq.gz",
        r2 = "trimmed/{sample}_R2_trimmed.fq.gz"
    threads: config["threads"]
    shell:
        """
        trim_galore --paired --quality 20 -o trimmed/ {input.r1} {input.r2}
        """

##########################################
# Step 2: 比对 (Bowtie2)
##########################################

rule align:
    input:
        r1 = "trimmed/{sample}_R1_trimmed.fq.gz",
        r2 = "trimmed/{sample}_R2_trimmed.fq.gz"
    output:
        "bam/{sample}.bam"
    params:
        index = config["genome_index"]
    threads: config["threads"]
    shell:
        """
        bowtie2 -p {threads} -x {params.index} -1 {input.r1} -2 {input.r2} -S temp/{wildcards.sample}.sam &&
        samtools view -bS temp/{wildcards.sample}.sam > {output} &&
        rm temp/{wildcards.sample}.sam
        """

##########################################
# Step 3: BAM 排序与索引
##########################################

rule sort_bam:
    input:
        "bam/{sample}.bam"
    output:
        "bam/{sample}_sorted.bam"
    shell:
        "samtools sort {input} -o {output}"

rule index_bam:
    input:
        "bam/{sample}_sorted.bam"
    output:
        "bam/{sample}_sorted.bam.bai"
    shell:
        "samtools index {input}"

##########################################
# Step 4: 构建 Hi-C 联系矩阵 (HiCExplorer)
##########################################

rule build_matrix:
    input:
        "bam/{sample}_sorted.bam"
    output:
        "hic/{sample}_contact_matrix.h5"
    params:
        bin_size = config.get("bin_size", 10000),
        chrom_sizes = config["chrom_sizes"],
        restriction_seq = config.get("restriction_seq", "GATC")
    shell:
        """
        hicBuildMatrix --samFiles {input} --binSize {params.bin_size} \
        --restrictionSequence {params.restriction_seq} --minMappingQuality 30 \
        -o {output} --chromosomeSizes {params.chrom_sizes}
        """
