import os,sys
'''
in=./C7.Lightseedling.ATACInput.u.s.bam

for i in K40m.CXL.Lightseedling.ATAC1.u.s.bam K41m.CXL.Lightseedling.ATAC2.u.s.bam
macs2 callpeak -q 0.01 -t $i -c $in -f BAM -g 3e+8 --nomodel --shift 100 --extsize 200 -n $i.AtAc
bed1=tmp.txt
#bed2=K40m.CXL.Lightseedling.ATAC1.u.s.bam.AtAc_summits.bed
gtf=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta.all.gtf
ref=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta

annotatePeaks.pl $bed1 $ref -gtf $gtf -gid > cxl.gtf.Anno.txt
#annotatePeaks.pl $bed2 $ref -gtf $gtf -gid > $1.k40m.gtf.Anno.txt


bed1=K41m.CXL.Lightseedling.ATAC2.u.s.bam.AtAc_summits.bed
bed2=K40m.CXL.Lightseedling.ATAC1.u.s.bam.AtAc_summits.bed
gtf=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta.all.gtf
ref=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta
idr -s *narrowpeak
cut -f1,2,3 idrValues.txt | sort -k1,1 -k2,2n > TMP
annotatePeaks.pl $bed1或($TMP) $ref -gtf $gtf -gid > $1.k41m.gtf.Anno.txt
annotatePeaks.pl $bed2或($TMP)$ref -gtf $gtf -gid > $1.k40m.gtf.Anno.txt

cut -f8 cxl.gtf.Anno.txt|cut -d' ' -f1| sort |uniq
'''
#idr -s *narrowpeak
#cut -f1,2,3 idrValues.txt | sort -k1,1 -k2,2n > TMP
path={path}
ref={ref}
for a in {samples}
do
    trim_galore -j 20 --illumina --gzip --basename $a --paired $path/${{a}}_R1.fq.gz $path/${{a}}_R2.fq.gz
    trim_galore -j 20 --illumina --gzip --basename $a --paired $path/${{a}}_R1.fastq.gz $path/${{a}}_R2.fastq.gz
    bowtie2 -X 1000 -p 10 -x $ref -1 $a_val_1.fq.gz -2 $a_val_2.fq.gz -S $a.sam 2> $a.map.log
    samtools view -Sb -F 4 -q 30 $a.sam -o $a.u.bam -@ 50
    samtools sort $a.u.bam -o $a.u.s.bam -@ 50
    samtools rmdup $a.u.s.bam $a.u.s.r.bam 2> $a.PCR.dup
done
inputs=xx.u.s.bam
for i in a b
do
macs2 callpeak -q 0.01 -t $i -c $inputs -f BAM -g 3e+8 --nomodel --shift 100 --extsize 200 -n $i.AtAc
idr -s *.ATAC
cut -f1,2,3 idrValues.txt | sort -k1,1 -k2,2n > TMP
import sys,os
def idr_name(Basename,id_name):
    with open(f'{Basename}.TMP') as file:
        o = open(f'{Basename}.bed','w')
        name=f'{Basename}_{id_name}Peak'
        number=1
        for line in file:
            line = line.strip().split('\t')
            infor = f'{line[0]}\t{line[1]}\t{line[2]}\t{name}{number:04d}\n'
            number+=1
            o.write(infor)
    o.close()
Basename=sys.argv[1]
id_name=sys.argv[2]
idr_name(Basename,id_name)
annotatePeaks.pl $bed1或($tmp.txt) $ref(.fa文件) -gtf $gtf -gid > $1.k41m.gtf.Anno.txt
annotatePeaks.pl $bed2或($tmp.txt)$ref -gtf $gtf -gid > $1.k40m.gtf.Anno.txt
cut -f8 cxl.gtf.Anno.txt|cut -d' ' -f1| sort |uniq



#在进行下述步骤前，要用samtools建立索引
samtools index MK159.u.s.r.bam
samtools index MK160.u.s.r.bam

for i in  MK159.u.s.r.bam  MK160.u.s.r.bam

do


bamCompare -b1 ${i} -b2 T3ChIPinput.m.u.s.bam  -o ${i}.log2ratio.bw  -p 10


done
bamCoverage --numberOfProcessors 30 -o $1.bin2RPKM.bw --normalizeUsing RPKM --binSize 2 -b $1
#(对所以文件)

#tmp.bed是指idrvaluescut之后生成tmp.bed文件

multiBigwigSummary BED-file -b *bin*bw -o mk.results.npz -p 30 --BED TMP.bed 
wait
for i in *npz
do
wait
plotCorrelation \
-in $i \
--corMethod spearman --skipZeros \
--plotTitle "Spearman Correlation of Read Counts" \
--whatToPlot heatmap --colorMap RdYlBu --plotNumbers \
-o $i.SpearmanCorr.png \
--outFileCorMatrix $i.Tab.tab

done
wait
#下面的bed文件从gff文件中取出
import os,sys
with open()as file:
    o=open('.bed','w')
    for line in file:
        line=line.strip()
        if 'gene'in line:
            line=line.split('\t')
            chrID = line[0]
            start = line[3]
            end = line[4]
            geneid= line[8].split(';')[0].split('=')[1]
            trend= line[6]
            o.write(f'{chrID}\t{start}\t{end}\t{geneid}\t{trend}\n')
    o.close()
for i in MK159.u.s.r.bam.log2ratio.bw MK160.u.s.r.bam.log2ratio.bw MK176.u.s.r.bam.log2ratio.bw
do
computeMatrix scale-regions -S ${i} -R /home/Bioinfoshare/Liu/ir1002.bed \

--beforeRegionStartLength 2000 \
--regionBodyLength 1000 \
--afterRegionStartLength 2000 \
--skipZeros \
-o /home/Bioinfoshare/Liu/bowtie2/atac/$i.1mat.gz \
--numberOfProcessors 50
wait

#plotHeatmap -m $i.matrix.mat.gz -out $i.Heatmap1.png
plotProfile -m $i.1mat.gz -out $i.1mat.gz.png
done
'''
这段代码主要分为两个阶段：ATAC-seq峰值的鉴定和下游分析，以及使用BigWig文件进行相关性分析。
1.ATAC-seq峰值的鉴定和下游分析
对两端序列(paired-end reads)进行质量控制：使用Trim Galore对序列进行质量修剪和剔除，并且压缩为gzip格式。
样本的比对：使用Bowtie2对剔除后的两端序列（fastq.gz）比对到参考基因组(ref)上。
SAM/BAM格式转换：使用samtools将比对结果转换为SAM和BAM格式。
对ATAC-seq数据进行峰值鉴定：使用macs2对BAM文件进行峰值鉴定，并生成对应的narrowPeak文件。
计算ATAC-seq峰值的重叠率：使用IDR（Irreproducible Discovery Rate）计算重叠率。
对峰值进行注释：使用annotatePeaks.pl脚本将峰值注释到基因组上。
对注释峰值进行分析：分析峰值与基因的关系。
2.BigWig文件相关性分析
对BAM文件计算比对率：使用bamCompare计算比对率并输出BigWig文件。
将BigWig文件转换为RPKM值：使用bamCoverage将BigWig文件转换为RPKM值。
对不同BigWig文件进行相关性分析：使用multiBigwigSummary计算不同BigWig文件之间的相关性，并以热图的形式输出。
计算区域矩阵：使用computeMatrix对BigWig文件计算区域矩阵，并对结果进行可视化。
'''