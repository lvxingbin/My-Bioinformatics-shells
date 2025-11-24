# Snakefile

import os
import yaml

# 加载配置文件
configfile: "config.yaml"

# 提取样本名称列表（即 config.yaml 中 samples 下的所有键）
SAMPLES = list(config["samples"].keys())

# 定义最终目标文件
rule all:
    input:
        "bigwig/control.bw",
        expand("peaks/{sample}_peaks.narrowPeak", sample=SAMPLES),
        expand("bigwig/{sample}.bw", sample=SAMPLES),
        "bam/control_sorted.rmdup.bam",
        "bam/control_sorted.rmdup.bam.bai",
        expand("bam/{sample}_sorted.rmdup.bam.bai", sample=SAMPLES),


# 创建目录
rule make_directories:
    output:
        directory("trimmed"),
        directory("bam"),
        directory("peaks"),
        directory("bigwig"),
        directory("logs")
    shell:
        "mkdir -p {output}"

########################################################
# 处理 ChIP 样本 (Treatment) 的流程
########################################################

rule trim:
    """
    使用 Trim Galore 对双端 ChIP 样本进行去接头和质量修剪
    """
    input:
        r1 = lambda wc: config["samples"][wc.sample]["r1"],
        r2 = lambda wc: config["samples"][wc.sample]["r2"]
    output:
        r1 = "trimmed/{sample}_val_1.fq.gz",
        r2 = "trimmed/{sample}_val_2.fq.gz"
    log:
        "logs/trim_{sample}.log"
    threads: config["threads"]
    shell:
        """
        trim_galore -j {threads} --nextera --paired --basename {wildcards.sample} -o trimmed/ {input.r1} {input.r2} > {log} 2>&1
        """

rule align:
    input:
        r1 = "trimmed/{sample}_val_1.fq.gz",
        r2 = "trimmed/{sample}_val_2.fq.gz"
    output:
        bam = "bam/{sample}.unsorted.bam",
        log = "logs/{sample}.Input.maplog",
        sam = temp("temp/{sample}.sam")
    params:
        index = config["genome_index"]
    threads: config["threads"]
    shell:
        """
        bowtie2 -X 1000 -p {threads} -x {params.index} -1 {input.r1} -2 {input.r2} -S {output.sam} 2> {output.log} &&
        samtools view -bS -F 4 -q 30 {output.sam} > {output.bam}
        """

rule sort_bam:
    """
    使用 samtools sort 对未排序 BAM 进行排序
    """
    input:
        "bam/{sample}.unsorted.bam"
    output:
        "bam/{sample}_sorted.bam"
    threads: config["threads"]
    shell:
        "samtools sort {input} -o {output} -@ {threads}"

rule rmdup:
    """
    去除 PCR 重复
    """
    input:
        "bam/{sample}_sorted.bam"
    output:
        "bam/{sample}_sorted.rmdup.bam"
    log:
        "logs/{sample}.PCR.dup"
    shell:
        "samtools rmdup {input} {output} 2> {log}"

rule index_bam:
    """
    对去重后的 BAM 文件建立索引
    """
    input:
        "bam/{sample}_sorted.rmdup.bam"
    output:
        "bam/{sample}_sorted.rmdup.bam.bai"
    threads: config["threads"]
    shell:
        "samtools index {input} -@ {threads}"

rule bam_to_bigwig:
    input:
        bam = "bam/{sample}_sorted.rmdup.bam",
        bai = "bam/{sample}_sorted.rmdup.bam.bai"
    output:
        "bigwig/{sample}.bw"
    threads: config["threads"]
    shell:
        "bamCoverage --numberOfProcessors {threads} --binSize 2 -b {input.bam} -o {output} --normalizeUsing RPKM"

rule macs2_callpeak:
    """
    使用 MACS3 对 ChIP 样本与对照进行峰调用
    """
    input:
        treatment = "bam/{sample}_sorted.rmdup.bam",
        control = "bam/control_sorted.rmdup.bam"
    output:
        "peaks/{sample}_peaks.narrowPeak"
    params:
        gsize = config["genome_size"],
        outdir = "peaks"
    shell:
        """
        macs3 callpeak -q 0.05 -t {input.treatment} -c {input.control} -f BAM -g {params.gsize} -n {wildcards.sample} \
        --outdir {params.outdir}
        """

########################################################
# 处理 Control 样本 (Input) 的流程
########################################################

rule trim_control:
    """
    使用 Trim Galore 对对照样本进行去接头和质量修剪
    """
    input:
        r1 = config["control"]["r1"],
        r2 = config["control"]["r2"]
    output:
        r1 = "trimmed/control_val_1.fq.gz",
        r2 = "trimmed/control_val_2.fq.gz"
    log:
        "logs/trim_control.log"
    threads: config["threads"]
    shell:
        """
        trim_galore -j {threads} --nextera --paired --basename control -o trimmed/ {input.r1} {input.r2} > {log} 2>&1
        """

rule align_control:
    """
    使用 Bowtie2 对修剪后的对照数据进行比对
    """
    input:
        r1 = "trimmed/control_val_1.fq.gz",
        r2 = "trimmed/control_val_2.fq.gz"
    output:
        bam = "bam/control.unsorted.bam",
        log = "logs/control.Input.maplog",
        sam = temp("temp/control.sam")
    params:
        index = config["genome_index"]
    threads: config["threads"]
    shell:
        """
        bowtie2 -X 1000 -p {threads} -x {params.index} -1 {input.r1} -2 {input.r2} -S {output.sam} 2> {output.log} &&
        samtools view -bS -F 4 -q 30 {output.sam} > {output.bam}
        """

rule sort_bam_control:
    """
    对对照的 BAM 文件进行排序
    """
    input:
        "bam/control.unsorted.bam"
    output:
        "bam/control_sorted.bam"
    threads: config["threads"]
    shell:
        "samtools sort {input} -o {output} -@ {threads}"

rule rmdup_control:
    """
    去除对照样本中的 PCR 重复
    """
    input:
        "bam/control_sorted.bam"
    output:
        "bam/control_sorted.rmdup.bam"
    log:
        "logs/control.PCR.dup"
    shell:
        "samtools rmdup {input} {output} 2> {log}"

rule index_bam_control:
    """
    对去重后的对照 BAM 文件建立索引
    """
    input:
        "bam/control_sorted.rmdup.bam"
    output:
        "bam/control_sorted.rmdup.bam.bai"
    threads: config["threads"]
    shell:
        "samtools index {input} -@ {threads}"

rule bam_to_bigwig_control:
    input:
        bam = "bam/control_sorted.rmdup.bam",
        bai = "bam/control_sorted.rmdup.bam.bai"
    output:
        "bigwig/control.bw"
    threads: config["threads"]
    shell:
        "bamCoverage --numberOfProcessors {threads} --binSize 2 -b {input.bam} -o {output} --normalizeUsing RPKM"