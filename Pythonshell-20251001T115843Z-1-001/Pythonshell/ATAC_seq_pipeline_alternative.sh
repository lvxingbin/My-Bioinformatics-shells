

ref_fa='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome.fa'
path='/home/Bioinfoshare/Isatis_indigotica_SongLan/ATAC/'
gtf='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis_indigotica_change_name_updata.gtf'
ref='/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/Unreleased/Isatis.genome'
name='sonlan'
ATAC1='MK343.MK448'
ATAC2='MK344.MK449'
Input='MK266.MK345'
<<EOF
trim_galore -j 20 --illumina --gzip --basename $ATAC1.ATAC1 --paired ${path}/${ATAC1}.ATAC1.R1.fq.gz ${path}/${ATAC1}.ATAC1.R2.fq.gz
trim_galore -j 20 --illumina --gzip --basename $ATAC2.ATAC2 --paired ${path}/${ATAC2}.ATAC2.R1.fq.gz ${path}/${ATAC2}.ATAC2.R2.fq.gz
trim_galore -j 20 --illumina --gzip --basename $Input.INPUT --paired ${path}/${Input}.ATACinput.R1.fq.gz ${path}/${Input}.ATACinput.R2.fq.gz

#trim_galore -j 20 --illumina --gzip --basename $a --paired $path/${{a}}_R1.fastq.gz $path/${{a}}_R2.fastq.gz
bowtie2 -X 1000 -p 10 -x $ref -1 ${ATAC1}.ATAC1\_val_1.fq.gz -2 ${ATAC1}.ATAC1\_val_2.fq.gz -S ${name}.ATAC1.sam 2> ${name}.ATAC1.map.log
bowtie2 -X 1000 -p 10 -x $ref -1 ${ATAC2}.ATAC2\_val_1.fq.gz -2 ${ATAC2}.ATAC2\_val_2.fq.gz -S ${name}.ATAC2.sam 2> ${name}.ATAC2.map.log
bowtie2 -X 1000 -p 10 -x $ref -1 ${Input}.INPUT\_val_1.fq.gz -2 ${Input}.INPUT\_val_2.fq.gz -S ${name}.Input.sam 2> ${name}.Input.map.log


# ATAC1 数据处理
samtools view -Sb -F 4 -q 30 ${name}.ATAC1.sam -o ${name}.ATAC1.u.bam -@ 30
samtools sort -n ${name}.ATAC1.u.bam -o ${name}.ATAC1.u.n.bam -@ 30  # 按 queryname 排序
samtools fixmate -m ${name}.ATAC1.u.n.bam ${name}.ATAC1.n.f.bam
samtools sort ${name}.ATAC1.n.f.bam -o ${name}.ATAC1.u.s.bam -@ 30   # 再次按坐标排序
samtools markdup -r -s ${name}.ATAC1.u.s.bam ${name}.ATAC1.s.m.bam 2> ${name}.ATAC1.PCR.dup

# ATAC2 数据处理 (同理)
samtools view -Sb -F 4 -q 30 ${name}.ATAC2.sam -o ${name}.ATAC2.u.bam -@ 30
samtools sort -n ${name}.ATAC2.u.bam -o ${name}.ATAC2.u.n.bam -@ 30  # 按 queryname 排序
samtools fixmate -m ${name}.ATAC2.u.n.bam ${name}.ATAC2.n.f.bam
samtools sort ${name}.ATAC2.n.f.bam -o ${name}.ATAC2.u.s.bam -@ 30   # 再次按坐标排序
samtools markdup -r -s ${name}.ATAC2.u.s.bam ${name}.ATAC2.s.m.bam 2> ${name}.ATAC2.PCR.dup

# Input 数据处理 (同理)
samtools view -Sb -F 4 -q 30 ${name}.Input.sam -o ${name}.Input.u.bam -@ 30
samtools sort -n ${name}.Input.u.bam -o ${name}.Input.u.n.bam -@ 30  # 按 queryname 排序
samtools fixmate -m ${name}.Input.u.n.bam ${name}.Input.n.f.bam
samtools sort ${name}.Input.n.f.bam -o ${name}.Input.u.s.bam -@ 30   # 再次按坐标排序
samtools markdup -r -s ${name}.Input.u.s.bam ${name}.Input.s.m.bam 2> ${name}.Input.PCR.dup
wait
rm *.sam *.u.bam *.m.bam *.n.f.bam *.u.n.bam

macs3 callpeak -q 0.05 -t $name.ATAC1.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 --nomodel --shift 100 --extsize 200 -n $name.ATAC1.macs
macs3 callpeak -q 0.05 -t $name.ATAC2.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 --nomodel --shift 100 --extsize 200 -n $name.ATAC2.macs
#narrow
macs3 callpeak -q 0.05 -t $name.ATAC1.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ATAC1.macs
macs3 callpeak -q 0.05 -t $name.ATAC2.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ATAC2.macs
#broad 
macs3 callpeak -q 0.05 -t $name.ATAC1.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ATAC1.macs --trackline --extsize 147 --broad --nomodel  --buffer-size 500000
macs3 callpeak -q 0.05 -t $name.ATAC2.u.s.bam -c $name.Input.u.s.bam -f BAM -g 2.8e+8 -n $name.ATAC2.macs --trackline --extsize 147 --broad --nomodel  --buffer-size 500000
conda run -n python367 idr -s $name.ATAC1.macs*na*eak $name.ATAC2.macs*na*eak
wait
cut -f1,2,3 idrValues.txt | sort -k1,1 -k2,2n > TMP.txt
wait

python /home/Bioinfoshare/idr2.py ATAC
#"""
#import sys,os
#def idr_name(Basename,id_name):
#    with open('TMP.txt') as file:
#        o = open(f'tmp.bed','w')
#        name=f'{Basename}_{id_name}Peak'
#      for line in file:
#          line = line.strip().split('\t')
##        number+=1
#            o.write(infor)
#    o.close()
#Basename=sys.argv[1]
#id_name=sys.argv[2]
#idr_name(Basename,id_name)
#"""

#annotatePeaks.pl tmp.bed $ref(.fa文件) -gtf $gtf -gid > $name.ATAC1.Anno.txt
annotatePeaks.pl tmp.bed $ref_fa -gtf $gtf -gid > $name.ATAC.Anno.txt
#cut -f8 cxl.gtf.Anno.txt|cut -d' ' -f1| sort |uniq
samtools index -M *.s.bam

bamCompare -b1 $name.ATAC1.u.s.bam -b2 $name.Input.u.s.bam  -o $name.ATAC1.log2ratio.bw  -p 30
bamCompare -b1 $name.ATAC2.u.s.bam -b2 $name.Input.u.s.bam  -o $name.ATAC2.log2ratio.bw  -p 30

bamCoverage --numberOfProcessors 30 -o $name.ATAC1.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $name.ATAC1.u.s.bam
bamCoverage --numberOfProcessors 30 -o $name.ATAC2.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $name.ATAC2.u.s.bam
bamCoverage --numberOfProcessors 30 -o $name.Input.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $name.Input.u.s.bam

multiBigwigSummary BED-file -b *bin*bw -o $name.Correlation.npz -p 30 --BED tmp.bed 
wait
plotCorrelation -in $name.Correlation.npz --corMethod spearman --skipZeros --plotTitle "Spearman Correlation of Read Counts" --whatToPlot heatmap --colorMap RdYlBu --plotNumbers -o $name.Correlation.SpearmanCorr.png --outFileCorMatrix $name.Correlation.Tab

python /home/Bioinfoshare/gtf-bed.py $gtf
#'''
#import os,sys
#path=sys.argv[1]
#with open(path)as file:
#    o=open('gtf.bed','w')
#    for line in file:
#        line=line.strip()
#        if 'gene'in line:
#            line=line.split('\t')
#            chrID = line[0]
#            start = line[3]
#            end = line[4]
#           geneid= line[8].split(';')[0].split('=')[1]
#            trend= line[6]
#            o.write(f'{chrID}\t{start}\t{end}\t{geneid}\t{trend}\n')
#    o.close()
#'''
computeMatrix scale-regions -S $name.ATAC1.log2ratio.bw -R gtf.bed --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o $name.ATAC1.1mat.gz --numberOfProcessors 50
computeMatrix scale-regions -S $name.ATAC2.log2ratio.bw -R gtf.bed --beforeRegionStartLength 2000 --regionBodyLength 1000 --afterRegionStartLength 2000 --skipZeros -o $name.ATAC2.1mat.gz --numberOfProcessors 50
plotProfile -m $name.ATAC1.1mat.gz -out $name.ATAC1.png
plotProfile -m $name.ATAC2.1mat.gz -out $name.ATAC2.png
#computeMatrix reference-point -R /home/huangmingkun/Ref_Genome/GmaxV4/Gmax_508_Wm82.a4.v1.gene.bed -S $1.bin2RPKM.bw --beforeRegionStartLength 2000 --afterRegionStartLength 2000 -o $1.rfp.matrix.mat.gz -bs 2 --skipZeros --numberOfProcessors $2
wait
#tss
#plotHeatmap -m $name.ATAC1.1mat.gz -out $name.Heatmap1.png
#plotProfile -m $name.ATAC2.1mat.gz -out $name.matrix.mat.gz.rfp.png
#merge bam files
#samtools merge -@ 30 tmp bam1 bam2
#samtools sort -@ 30 tmp -o merge.s.bam
#rm tmp
####next 组蛋白
#broad Peak ： macs2 callpeak -c Input.bam -t ChIP.bam -n ChIP.board --trackline --extsize 147 --broad -q 0.05 --nomodel -g 1.0e+9 --buffer-size 500000
#NarrowPeak:  macs2 callpeak -c Input.bam -t ChIP.bam -n ChIP.narrow  -q 0.05 -g 1.0e+9