'''
trim_galore -j 20 --illumina --gzip --paired /home/LiangQ/CXL_RawData/F1_s5-9-33_H2KMKCCXY_L4_1.clean.fq.gz /home/LiangQ/CXL_RawData/F1_s5-9-33_H2KMKCCXY_L4_2.clean.fq.gz

hisat2 -p 10 -x /home/LiangQ/Ref_Genome/Gmax_508_v4.0 -1 F1_s5-9-33_H2KMKCCXY_L4_1.clean*1_val_1*fq.gz -2 F1_s5-9-33_H2KMKCCXY_L4_2.clean*2_val_2*fq.gz --dta-cufflinks -S F1_s5-9-33_H2KMKCCXY_L4_.clean.sam 2> F1_s5-9-33_H2KMKCCXY_L4_.hista2.log

samtools view -F 4 -q 10 F1_s5-9-33_H2KMKCCXY_L4_.clean.sam -o F1_s5-9-33_H2KMKCCXY_L4_.clean.bam

samtools sort  F1_s5-9-33_H2KMKCCXY_L4_.clean.bam -o  F1_s5-9-33_H2KMKCCXY_L4_.clean.s.bam


#数据文件
path=/home/LiangQ/CXL_RawData
cxl=/home/MKBiolab/Ref_genome/CXL/CXL_1.build.chr

for i in F2_s5-9-34_H2KMKCCXY_L4 F3_s5-9-35_H2KMKCCXY_L4 R1_s5-9-29_H2KMKCCXY_L8 R2_s5-9-30_H2KCNCCXY_L4 R3_s5-9-31_H2KMKCCXY_L4
do
trim_galore -j 10 --illumina --gzip --basename ${i} --paired $path/${i}\_1.clean.fq.gz $path/${i}\_2.clean.fq.gz
hisat2 -p 10 -x $cxl -1 ${i}\_val_1.fq.gz -2 ${i}\_val_2.fq.gz --dta-cufflinks -S ${i}.sam 2> ${i}.hista2.log
samtools view -F 4 -q 10 ${i}.sam -o ${i}.bam
samtools sort  ${i}.bam -o  ${i}.s.bam

done

for a in F1_s5-9-33_H2KMKCCXY_L4
do
trim_galore -j 10 --illumina --gzip --basename ${a} --paired $path/${a}\_1.clean.fq.gz $path/${a}\_2.clean.fq.gz
hisat2 -p 10 -x $cxl -1 ${a}\_val_1.fq.gz -2 ${a}\_val_2.fq.gz --dta-cufflinks -S ${a}.sam 2> ${a}.hista2.log
samtools view -F 4 -q 10 ${a}.sam -o ${a}.bam
samtools sort  ${a}.bam -o  ${a}.s.bam

done
'''


#Lrep1_R1.fastq.gz  Lrep1_R2.fastq.gz  Lrep2_R1.fastq.gz  Lrep2_R2.fastq.gz  Lrep3_R1.fastq.gz  Lrep3_R2.fastq.gz
#数据文件
path=$1
#/home/LiangQ/CXL_RawData
cxl=$2
#/home/MKBiolab/Ref_genome/CXL/CXL_1.build.chr
#val1=`ls $path/$1 |cut -d '/' -f5 |cut -d "_" -f1`  
#val2=`ls $path/$2 |cut -d '/' -f5 |cut -d "_" -f1`  
for a in $3 $4 $5
do
trim_galore -j 10 --illumina --gzip --basename ${a} --paired $path/${a}\_R1.fastq.gz $path/${a}\_R2.fastq.gz
hisat2 -p 10 -x $cxl -1 ${a}\_val_1.fq.gz -2 ${a}\_val_2.fq.gz --dta-cufflinks -S ${a}.sam 2> ${a}.hista2.log
samtools view -F 4 -q 10 ${a}.sam -o ${a}.bam
samtools sort  ${a}.bam -o  ${a}.s.bam

done
hisat2-build -p 16 /home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta CXLgenome.gapfree.v2.0 
bowtie2-build -p 16 /home/LiangQ/Lvxingbin/CXLT2Trefgenome/CXLgenome.gapfree.v2.0.fasta CXLgenome.gapfree.v2.0 