#!/bin/bash

# Define paths and variables
ref_fa='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome.fa'
path='/home/Bioinfoshare/Isatis_indigotica_SongLan/Histone'
gtf='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis_indigotica_change_name_updata.gff'
ref='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome'
name='sonlan'

# Define ChIP and Input samples
ChIP1='MK291'
ChIP2='MK292'
ChIP3='MK293'
ChIP4='MK294'
ChIP5='MK295'
ChIP6='MK296'
ChIP7='MK297'
ChIP8='MK298'
ChIP9='MK299'
ChIP10='MK300'
ChIP11='MK301'
ChIP12='MK302'
Input='MK303'

# Define broad and narrow peak samples as arrays
broad=(MK291 MK292 MK299 MK300 MK301 MK302)  # ChIP1, ChIP2, ChIP9, ChIP10, ChIP11, ChIP12
narrow=(MK293 MK294 MK295 MK296 MK297 MK298)  # ChIP3, ChIP4, ChIP5, ChIP6, ChIP7, ChIP8

# **Step 1: Trim and Align Reads**
# Process ChIP samples
for i in {1..12}; do
    eval sample=\$ChIP$i
    trim_galore -j 40 --nextera --gzip --basename ${sample}.ChIP --paired ${path}/${sample}_R1.fq.gz ${path}/${sample}_R2.fq.gz
    bowtie2 -X 1000 -p 40 -x "$ref" -1 ${sample}.ChIP_val_1.fq.gz -2 ${sample}.ChIP_val_2.fq.gz -S ${name}.ChIP$i.sam 2> ${name}.ChIP$i.map.log
done

# Process Input sample
trim_galore -j 40 --nextera --gzip --basename "$Input.INPUT" --paired ${path}/${Input}_R1.fq.gz ${path}/${Input}_R2.fq.gz
bowtie2 -X 1000 -p 40 -x "$ref" -1 ${Input}.INPUT_val_1.fq.gz -2 ${Input}.INPUT_val_2.fq.gz -S ${name}.Input.sam 2> ${name}.Input.map.log
wait  # Wait for all background processes to complete

# **Step 2: Process Alignments with Samtools**
# Process ChIP samples
for i in {1..12}; do
    samtools view -Sb -F 4 -q 30 ${name}.ChIP$i.sam -o ${name}.ChIP$i.u.bam -@ 30
    samtools sort -n ${name}.ChIP$i.u.bam -o ${name}.ChIP$i.u.n.bam -@ 30
    samtools fixmate -m ${name}.ChIP$i.u.n.bam ${name}.ChIP$i.n.f.bam
    samtools sort ${name}.ChIP$i.n.f.bam -o ${name}.ChIP$i.u.s.bam -@ 30
    samtools markdup -r -s ${name}.ChIP$i.u.s.bam ${name}.ChIP$i.s.m.bam 2> ${name}.ChIP$i.PCR.dup &
done

# Process Input sample
samtools view -Sb -F 4 -q 30 ${name}.Input.sam -o ${name}.Input.u.bam -@ 30
samtools sort -n ${name}.Input.u.bam -o ${name}.Input.u.n.bam -@ 30
samtools fixmate -m ${name}.Input.u.n.bam ${name}.Input.n.f.bam
samtools sort ${name}.Input.n.f.bam -o ${name}.Input.u.s.bam -@ 30
samtools markdup -r -s ${name}.Input.u.s.bam ${name}.Input.s.m.bam 2> ${name}.Input.PCR.dup &
wait

# Clean up intermediate files
rm *.sam *.u.bam *.n.f.bam *.u.n.bam

# **Step 3: Peak Calling**
for i in {1..12}; do
    eval sample=\$ChIP$i
    if [ $i -ge 3 ] && [ $i -le 8 ]; then
        # Narrow peak calling (ChIP3 to ChIP8: MK293-MK298)
        macs3 callpeak -q 0.05 -t ${name}.ChIP$i.s.m.bam -c ${name}.Input.s.m.bam -f BAM -g 2.8e+8 -n ${name}.ChIP$i.macs &
    else
        # Broad peak calling (ChIP1, ChIP2, ChIP9-ChIP12: MK291, MK292, MK299-MK302)
        macs3 callpeak -q 0.05 -t ${name}.ChIP$i.s.m.bam -c ${name}.Input.s.m.bam -f BAM -g 2.8e+8 -n ${name}.ChIP$i.macs --broad --extsize 147 --nomodel --buffer-size 500000 &
    fi
done
wait

# **Step 4: Generate BigWig Files**
for i in {1..12}; do
    bamCompare -b1 ${name}.ChIP$i.s.m.bam -b2 ${name}.Input.s.m.bam -o ${name}.ChIP$i.log2ratio.bw -p 30 &
    bamCoverage --numberOfProcessors 30 -o ${name}.ChIP$i.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b ${name}.ChIP$i.s.m.bam &
done
bamCoverage --numberOfProcessors 30 -o ${name}.Input.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b ${name}.Input.s.m.bam &
wait

# **Step 5: IDR and Downstream Analysis for Each Histone Mark**
declare -A histone_pairs
histone_pairs=( ["H3K4me1"]="1 2" ["H3K4me3"]="3 4" ["H3K9ac"]="5 6" ["H3K27ac"]="7 8" ["H3K36me3"]="9 10" ["H3K27me3"]="11 12" )

for mark in "${!histone_pairs[@]}"; do
    pair=(${histone_pairs[$mark]})
    idr -s ${name}.ChIP${pair[0]}.macs_*narrowPeak ${name}.ChIP${pair[1]}.macs_*narrowPeak -o ${mark}idr.txt
    cut -f1,2,3 ${mark}idr.txt | sort -k1,1 -k2,2n > ${mark}_tmp.txt
    python /home/Bioinfoshare/idr2.py ChIP songlan  # Assuming this outputs tmp.bed from ${mark}_tmp.txt
    mv tmp.bed ${mark}_tmp.bed
    annotatePeaks.pl ${mark}_tmp.bed "$ref_fa" -gff "$gtf" -gid > ${name}.${mark}idr.Anno.txt
    multiBigwigSummary BED-file -b *.bin*bw -o ${name}.${mark}idrCorrelation.npz -p 30 --BED ${mark}_tmp.bed
    plotCorrelation -in ${name}.${mark}idrCorrelation.npz --corMethod spearman --skipZeros --plotTitle "Spearman Correlation of Read Counts for $mark" --whatToPlot heatmap --colorMap RdYlBu --plotNumbers -o ${name}.${mark}Correlation.SpearmanCorr.png --outFileCorMatrix ${name}.${mark}Correlation.Tab &
done
wait

# **Step 6: Generate Metaplots and Heatmaps**
python /home/Bioinfoshare/gtf-bed.py "$gtf"  # Convert GTF to BED
for i in {1..12}; do
    computeMatrix scale-regions -S ${name}.ChIP$i.log2ratio.bw -R gtf.bed --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o ${name}.ChIP$i.mat.gz --numberOfProcessors 50
    plotProfile -m ${name}.ChIP$i.mat.gz -out ${name}.ChIP$i.profile.png
    plotHeatmap -m ${name}.ChIP$i.mat.gz -out ${name}.ChIP$i.heatmap.png &
done
wait
