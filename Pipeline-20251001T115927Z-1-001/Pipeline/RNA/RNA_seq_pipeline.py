# Snakefile

import os
import yaml

# Load configuration
configfile: "/home/Bioinfoshare/b-promoter/fqdata/sra/config.yaml"

# Get sample IDs from config
SAMPLES = list(config["samples"].keys())

# Helper function to get full FASTQ path
def get_fastq_path(wildcards, read_num):
    sample_id = wildcards.sample
    file_prefix = config["samples"][sample_id]
    suffix = config[f"fastq_suffix{read_num}"]
    return f"{config['fastq_dir']}/{file_prefix}{suffix}"

# Helper function to get TrimGalore report path
def get_trim_report_path(wildcards, read_num):
    sample_id = wildcards.sample
    file_prefix = config["samples"][sample_id]
    suffix = config[f"fastq_suffix{read_num}"]
    report_basename = f"{file_prefix}{suffix}_trimming_report.txt"
    return f"{config['output_dir']}/trimmed/{report_basename}"

# Helper function to get BAM files for cuffdiff/cuffnorm
def get_bams_for_samples(sample_ids):
    return expand(f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam", sample=sample_ids)

# --- Target Rule: Define final output files ---
rule all:
    input:
        expand(f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam", sample=SAMPLES),
        expand(f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam.bai", sample=SAMPLES)

# --- Rule: Quality Control and Trimming with TrimGalore ---
rule trim_galore:
    input:
        r1 = lambda wildcards: get_fastq_path(wildcards, 1),
        r2 = lambda wildcards: get_fastq_path(wildcards, 2)
    output:
        val_r1 = f"{config['output_dir']}/trimmed/{{sample}}_1_val_1.fq.gz",
        val_r2 = f"{config['output_dir']}/trimmed/{{sample}}_2_val_2.fq.gz",
        report_r1 = f"{config['output_dir']}/trimmed/{{sample}}_1.fastq.gz_trimming_report.txt",
        report_r2 = f"{config['output_dir']}/trimmed/{{sample}}_2.fastq.gz_trimming_report.txt"
    params:
        cores = config["params"]["trim_galore"]["cores"],
        extra = config["params"]["trim_galore"]["extra"] + " --gzip",
        outdir = f"{config['output_dir']}/trimmed"
    log:
        f"{config['output_dir']}/logs/trim_galore/{{sample}}.log"
    #conda:
        #"envs/qc_map.yaml"
    threads: config["params"]["trim_galore"]["cores"]
    shell:
        "mkdir -p {params.outdir} && "
        "trim_galore -j {threads} {params.extra} "
        "--output_dir {params.outdir} "
        "{input.r1} {input.r2} > {log} 2>&1"
# --- Rule: Alignment with HISAT2 ---
rule hisat2_align:
    input:
        r1 = f"{config['output_dir']}/trimmed/{{sample}}_1_val_1.fq.gz",
        r2 = f"{config['output_dir']}/trimmed/{{sample}}_2_val_2.fq.gz",
        idx_file = "/home/Bioinfoshare/b-promoter/fqdata/sra/fq.1.ht2"
    output:
        sam = temp(f"{config['output_dir']}/aligned/{{sample}}.sam"),
        summary = f"{config['output_dir']}/logs/hisat2/{{sample}}.summary.log"
    params:
        cores = config["params"]["hisat2"]["cores"],
        extra = config["params"]["hisat2"]["extra"],
        idx_prefix = "/home/Bioinfoshare/b-promoter/fqdata/sra/fq"
    log:
        config['output_dir'] + "/logs/hisat2/{sample}.log"
    #conda:
        #"envs/qc_map.yaml"
    threads: config["params"]["hisat2"]["cores"]
    shell:
        "mkdir -p $(dirname {output.sam}) && "
        "hisat2 -p {threads} {params.extra} "
        "-x {params.idx_prefix} "
        "-1 {input.r1} -2 {input.r2} "
        "-S {output.sam} "
        "2> {output.summary} > {log}"

# --- Rule: Convert SAM to BAM, filter ---
rule samtools_view_filter:
    input:
        sam = f"{config['output_dir']}/aligned/{{sample}}.sam"
    output:
        bam = temp(f"{config['output_dir']}/aligned/{{sample}}.filtered.bam")
    params:
        threads = config["params"]["samtools_view"]["threads"],
        mapq = config["params"]["samtools_view"]["mapq"],
        filter_flags = config["params"]["samtools_view"]["filter_flags"]
    log:
        config['output_dir'] + "/logs/samtools_view/{sample}.log"
    #conda:
        #"envs/qc_map.yaml"
    threads: config["params"]["samtools_view"]["threads"]
    shell:
        "samtools view -@ {threads} -b -F {params.filter_flags} -q {params.mapq} "
        "-o {output.bam} {input.sam} > {log} 2>&1"

# --- Rule: Sort BAM file ---
rule samtools_sort:
    input:
        bam = f"{config['output_dir']}/aligned/{{sample}}.filtered.bam"
    output:
        sorted_bam = f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam"
    params:
        threads = config["params"]["samtools_sort"]["threads"],
        prefix = temp(f"{config['output_dir']}/sorted_bam/{{sample}}.s.sort_tmp")
    log:
        config['output_dir'] + "/logs/samtools_sort/{sample}.log"
    #conda:
        #"envs/qc_map.yaml"
    threads: config["params"]["samtools_sort"]["threads"]
    shell:
        "mkdir -p $(dirname {output.sorted_bam}) && "
        "samtools sort -@ {threads} -o {output.sorted_bam} {input.bam} > {log} 2>&1"

# --- Rule: Index sorted BAM file ---
rule samtools_index:
    input:
        bam = f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam"
    output:
        bai = f"{config['output_dir']}/sorted_bam/{{sample}}.s.bam.bai"
    log:
        config['output_dir'] + "/logs/samtools_index/{sample}.log"
    #conda:
        #"envs/qc_map.yaml"
    threads: 1
    shell:
        "samtools index {input.bam} > {log} 2>&1"
