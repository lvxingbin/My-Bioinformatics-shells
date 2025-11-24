import pandas as pd
import os,sys
import scipy.stats as stats
import subprocess
import sys,os
rna_seq='''
path=/home/LiangQ/CXL_RawData
cxl=/home/LiangQ/Lvxingbin/CXLT2Trefgenome/hisat2/CXLgenome.gapfree.v2.0
for i in Lrep1 Lrep2 Lrep3
do
    #trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_1.clean.fq.gz $path/${i}_2.clean.fq.gz
    trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_R1.fastq.gz $path/${i}_R2.fastq.gz
    wait
    hisat2 -p 10 -x $cxl -1 $i_val_1.fq.gz -2 $i_val_2.fq.gz --dta-cufflinks -S $i.sam 2> $i.hista2.log
    wait
    samtools view -F 4 -q 10 $i.sam -o $i.bam
    samtools sort $i.bam -o $i.s.bam
done
for i in R1_s5-9-29_H2KMKCCXY_L8 R2_s5-9-30_H2KCNCCXY_L4 R3_s5-9-31_H2KMKCCXY_L4
do
    trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_1.clean.fq.gz $path/${i}_2.clean.fq.gz
    #trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_R1.fastq.gz $path/${i}_R2.fastq.gz
    wait
    hisat2 -p 10 -x $cxl -1 $i_val_1.fq.gz -2 $i_val_2.fq.gz --dta-cufflinks -S $i.sam 2> $i.hista2.log
    wait
    samtools view -F 4 -q 10 $i.sam -o $i.bam
    samtools sort $i.bam -o $i.s.bam
done
'''
subprocess.run(args=rna_seq,shell=True)
atac_seq='''
path={path}
ref={ref}
for a in {samples}
do
    trim_galore -j 20 --illumina --gzip --basename $a --paired $path/${a}_R1.fq.gz $path/${a}_R2.fq.gz
    trim_galore -j 20 --illumina --gzip --basename $a --paired $path/${a}_R1.fastq.gz $path/${a}_R2.fastq.gz
    bowtie2 -X 1000 -p 10 -x $ref -1 $a_val_1.fq.gz -2 $a_val_2.fq.gz -S $a.sam 2> $a.map.log
    samtools view -Sb -F 4 -q 30 $a.sam -o $a.u.bam -@ 50
    samtools sort $a.u.bam -o $a.u.s.bam -@ 50
    samtools rmdup $a.u.s.bam $a.u.s.r.bam 2> $a.PCR.dup
done
'''
subprocess.run(args=atac_seq,shell=True)
def cuffdiff(gtf,path,cuffdiff_samples_A,cuffdiff_samples_B):
    cuffdiff_samples_A= [os.path.join(path, file) for file in cuffdiff_samples_A]
    cuffdiff_samples_B= [os.path.join(path, file) for file in cuffdiff_samples_B]
    cuffdiff_command = f'''
gtf={gtf}
path={path}
cuffdiff_samples_A='{cuffdiff_samples_A}'
cuffdiff_samples_B='{cuffdiff_samples_B}'
cuffdiff -o cuffdiff.BvsD -L B,D {gtf} {cuffdiff_samples_A[0]},{cuffdiff_samples_A[1]},{cuffdiff_samples_A[2]} {cuffdiff_samples_B[0]},{cuffdiff_samples_B[1]},{cuffdiff_samples_B[2]}
cuffdiff -o cuffdiff.FvsD -L F,D {gtf} {cuffdiff_samples_A[3]},{cuffdiff_samples_A[4]},{cuffdiff_samples_A[5]} {cuffdiff_samples_B[0]},{cuffdiff_samples_B[1]},{cuffdiff_samples_B[2]}
cuffdiff -o cuffdiff.LvsD -L L,D {gtf} {cuffdiff_samples_A[6]},{cuffdiff_samples_A[7]},{cuffdiff_samples_A[8]} {cuffdiff_samples_B[0]},{cuffdiff_samples_B[1]},{cuffdiff_samples_B[2]}
    '''
    subprocess.run(args=cuffdiff_command,shell=True)
def run_cuffnorm(gtf,path,name,cuffnorm_files_A,cuffnorm_files_B):
    formatted_files_A = ' '.join([os.path.join(path, file) for file in cuffnorm_files_A])
    formatted_files_B = ' '.join([os.path.join(path, file) for file in cuffnorm_files_B])
    cuffnorm = f'''
gtf={gtf}
path={path}
cuffnorm_files_A='{formatted_files_A}'
cuffnorm_files_B='{formatted_files_B}'
nameA={name}
cuffnorm -o CXL_Cuffnorm -p 10 -L $nameA $gtf $cuffnorm_files_A $cuffnorm_files_B
'''
    subprocess.run(args=cuffnorm,shell=True)
def cuffdiffget(fpkm_table_file):#[a,b,c]
    for u in fpkm_table_file:
        dir_name = u.strip().split('/')[-2]
        o = open(f'{dir_name}_cuffdiffget','w')
        o.write('geneID\tsample1\tsample2\tvalue_1\tvalue_2\tlog2(fold_change)\tp-value\tq-value\n')
        for i in open(u):#'../cuffdiff.DvsF/fpkm_table'
            i = i.strip()
            if i.startswith('test_id'):
                continue
            table = i.split('\t')
            if float(table[9])>=0.58 and float(table[-2])<=0.05 and table[-1]== 'yes':
                echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"Up"])
            elif float(table[9])<=0.58 and float(table[-2])<=0.05 and table[-1]=='yes':
                echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"down"])
            else:
                echo="\t".join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"NS"])
            o.write(echo+'\n')
