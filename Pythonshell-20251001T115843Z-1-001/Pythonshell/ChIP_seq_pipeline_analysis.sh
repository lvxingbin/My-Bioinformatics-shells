#!/bin/bash

ref_fa='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome.fa'
path='/home/Bioinfoshare/Isatis_indigotica_SongLan/Histone'
gtf='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis_indigotica_change_name_updata.gtf'
ref='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome'
name='sonlan'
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
broad=[MK302,MK301,MK291,MK292,MK299,MK300]
narrow=[MK293,MK294,MK295,MK296,MK297,MK298]
for i in {1..12}
do
	eval sample=\$ChIP$i
	trim_galore -j 20 --illumina --gzip --basename ${sample}.ChIP --paired ${path}/${sample}_R1.fq.gz ${path}/${sample}_R2.fq.gz

	# 比对到参考基因组
	bowtie2 -X 1000 -p 10 -x $ref -1 ${sample}.ChIP_val_1.fq.gz -2 ${sample}.ChIP_val_2.fq.gz -S ${name}.ChIP$i.sam 2> ${name}.ChIP$i.map.log

	# samtools 处理流程
	samtools view -Sb -F 4 -q 30 ${name}.ChIP$i.sam -o ${name}.ChIP$i.u.bam -@ 30
	samtools sort -n ${name}.ChIP$i.u.bam -o ${name}.ChIP$i.u.n.bam -@ 30
	samtools fixmate -m ${name}.ChIP$i.u.n.bam ${name}.ChIP$i.n.f.bam
	samtools sort ${name}.ChIP$i.n.f.bam -o ${name}.ChIP$i.u.s.bam -@ 30
	samtools markdup -r -s ${name}.ChIP$i.u.s.bam ${name}.ChIP$i.s.m.bam 2> ${name}.ChIP$i.PCR.dup
done
trim_galore -j 20 --illumina --gzip --basename $Input.INPUT --paired ${path}/${Input}_R1.fq.gz ${path}/${Input}_R2.fq.gz
wait
bowtie2 -X 1000 -p 10 -x $ref -1 ${Input}.INPUT\_val_1.fq.gz -2 ${Input}.INPUT\_val_2.fq.gz -S ${name}.Input.sam 2> ${name}.Input.map.log
wait
for i in {1..12}
do
	eval sample=\$ChIP$i
	samtools view -Sb -F 4 -q 30 ${name}.ChIP$i.sam -o ${name}.ChIP$i.u.bam -@ 30
	samtools sort -n ${name}.ChIP$i.u.bam -o ${name}.ChIP$i.u.n.bam -@ 30  # 按 queryname 排序
	samtools fixmate -m ${name}.ChIP$i.u.n.bam ${name}.ChIP$i.n.f.bam
	samtools sort ${name}.ChIP$i.n.f.bam -o ${name}.ChIP$i.u.s.bam -@ 30   # 再次按坐标排序
	samtools markdup -r -s ${name}.ChIP$i.u.s.bam ${name}.ChIP$i.s.m.bam 2> ${name}.ChIP$i.PCR.dup
done

# Input 数据处理 (同理)
samtools view -Sb -F 4 -q 30 ${name}.Input.sam -o ${name}.Input.u.bam -@ 30
samtools sort -n ${name}.Input.u.bam -o ${name}.Input.u.n.bam -@ 30  # 按 queryname 排序
samtools fixmate -m ${name}.Input.u.n.bam ${name}.Input.n.f.bam
samtools sort ${name}.Input.n.f.bam -o ${name}.Input.u.s.bam -@ 30   # 再次按坐标排序
samtools markdup -r -s ${name}.Input.u.s.bam ${name}.Input.s.m.bam 2> ${name}.Input.PCR.dup

wait
rm *.sam *.u.bam *.m.bam *.n.f.bam *.u.n.bam'
#narrow
for i in {1..12}
do
	eval sample=\$ChIP$i
	if %sample in $narrow:
		macs3 callpeak -q 0.05 -t $name.ChIP$i.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ChIP$i.macs
	#broad 
	if $sample in $broad:
		macs3 callpeak -q 0.05 -t $name.ChIP$i.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ChIP$i.macs --trackline --extsize 147 --broad --nomodel  --buffer-size 500000
done
wait
samtools index -M *.s.bam
for i in {1..12}
do
	eval sample=\$ChIP$i
	bamCompare -b1 $name.ChIP$i.u.s.bam -b2 $name.Input.u.s.bam  -o $name.ChIP$i.log2ratio.bw  -p 30
	bamCoverage --numberOfProcessors 30 -o $name.ChIP$i.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $name.ChIP$i.u.s.bam
done
wait
bamCoverage --numberOfProcessors 30 -o $name.Input.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $name.Input.u.s.bam

idr -s $name.ChIP1.macs*na*eak $name.ChIP2.macs*na*eak -o H3K4me1idr.txt
wait
cut -f1,2,3 H3K4me1idr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K4me1idr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K4me1idrCorrelation.npz -p 30 --BED tmp.bed 

wait
idr -s $name.ChIP3.macs*na*eak $name.ChIP4.macs*na*eak -o H3K4me3idr.txt
wait
cut -f1,2,3 H3K4me3idr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K4me3idr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K4me3idrCorrelation.npz -p 30 --BED tmp.bed 

wait
idr -s $name.ChIP5.macs*na*eak $name.ChIP6.macs*na*eak -o H3K9acidr.txt
wait
cut -f1,2,3 H3K9acidr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K9acidr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K9acidrCorrelation.npz -p 30 --BED tmp.bed 

wait
idr -s $name.ChIP7.macs*na*eak $name.ChIP8.macs*na*eak -o H3K27acidr.txt
wait
cut -f1,2,3 H3K27acidr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K27acidr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K27acidrCorrelation.npz -p 30 --BED tmp.bed 

wait
idr -s $name.ChIP9.macs*na*eak $name.ChIP10.macs*na*eak -o H3K36me3idr.txt
wait
cut -f1,2,3 H3K36me3idr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K36me3idr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K36me3idrCorrelation.npz -p 30 --BED tmp.bed 

wait
idr -s $name.ChIP11.macs*na*eak $name.ChIP12.macs*na*eak -o H3K27me3idr.txt
wait
cut -f1,2,3 H3K27me3idr.txt | sort -k1,1 -k2,2n > TMP.txt
wait
python /home/Bioinfoshare/idr2.py ChIP songlan
wait
annotatePeaks.pl tmp.bed $ref_fa -gff $gtf -gid > $name.H3K27me3idr.Anno.txt
multiBigwigSummary BED-file -b *bin*bw -o $name.H3K27me3idrCorrelation.npz -p 30 --BED tmp.bed 

wait



#cut -f8 cxl.gtf.Anno.txt|cut -d' ' -f1| sort |uniq


wait
#这里帮我加根据组蛋白分别运行比如H3K27me3idrCorrelation.npz运行一次，其他的也运行。根据上文，后续的代码同样如此
plotCorrelation -in $name.Correlation.npz --corMethod spearman --skipZeros --plotTitle "Spearman Correlation of Read Counts" --whatToPlot heatmap --colorMap RdYlBu --plotNumbers -o $name.Correlation.SpearmanCorr.png --outFileCorMatrix $name.Correlation.Tab

python /home/Bioinfoshare/gtf-bed.py $gtf
for i in {1..12}
do
	eval sample=\$ChIP$i
	computeMatrix scale-regions -S $name.ChIP$i.log2ratio.bw -R gtf.bed --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o $name.ChIP$i.1mat.gz --numberOfProcessors 50
	plotProfile -m $name.ChIP$i.1mat.gz -out $name.ChIP$i.png
done
wait
#tss
for i in {1..12}
do
	eval sample=\$ChIP$i
	plotHeatmap -m $name.ChIP$i.1mat.gz -out $name.Heatmap$i.png
	plotProfile -m $name.ChIP$i.1mat.gz -out $name.matrix.mat.gz.rfp.png
done