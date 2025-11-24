#优化版，未实验
import pandas as pd
import os,sys
import scipy.stats as stats
from Bio import SeqIO

def run_rna_seq(path, cxl, rna_samples):
    sh_code = '''
path=/home/Bioinfoshare/ChangeAnnoCxl
cxl=/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/CXL_1.build.chr
for i in B1_s5-8-17_H2KMKCCXY_L5 B2_s5-8-18_H2KMKCCXY_L5 B3_s5-8-19_H2KMKCCXY_L5  F1_s5-9-33_H2KMKCCXY_L4  F2_s5-9-34_H2KMKCCXY_L4  F3_s5-9-35_H2KMKCCXY_L4 R1_s5-9-29_H2KMKCCXY_L8 R2_s5-9-30_H2KMKCCXY_L4 R3_s5-9-31_H2KMKCCXY_L4
do
    trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_1.clean.fq.gz $path/${i}_2.clean.fq.gz
    #trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_R1.fastq.gz $path/${i}_R2.fastq.gz
    wait
    hisat2 -p 10 -x $cxl -1 ${i}_val_1.fq.gz -2 ${i}_val_2.fq.gz --dta-cufflinks -S ${i}.sam 2> ${i}.hista2.log
    wait
    samtools view -F 4 -q 10 ${i}.sam -o ${i}.bam
    samtools sort $i.bam -o ${i}.s.bam
done
for i in Drep1 Drep2 Drep3 Lrep1 Lrep2 Lrep3
do
    #trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_1.clean.fq.gz $path/${i}_2.clean.fq.gz
    trim_galore -j 10 --illumina --gzip --basename $i --paired $path/${i}_R1.fastq.gz $path/${i}_R2.fastq.gz
    wait
    hisat2 -p 10 -x $cxl -1 ${i}_val_1.fq.gz -2 ${i}_val_2.fq.gz --dta-cufflinks -S ${i}.sam 2> ${i}.hista2.log
    wait
    samtools view -F 4 -q 10 ${i}.sam -o ${i}.bam
    samtools sort $i.bam -o ${i}.s.bam
done
#!/bin/bash

path=/home/Bioinfoshare/Isatis_indigotica_SongLan/RNA-seq
cxl=/home/Bioinfoshare/Isatis_indigotica_SongLan/RefGenome/HR_version/Iin.genome.fa

# 提取文件名前缀,忽略重复编号(如_DL12_1,_DL12_2)
for condition in $(ls $path | grep -oP '^[^_]+(?=_)' | sort | uniq)
do
    # 对于每个重复 (1, 2, 3)
    for rep in 1 2 3
    do
        R1="${path}/${condition}_${rep}_1.fq.gz"
        R2="${path}/${condition}_${rep}_2.fq.gz"

        # 检查R1和R2文件是否存在
        if [[ -f "$R1" && -f "$R2" ]]; then
            echo "Processing: ${condition}_${rep}"

            # 运行 trim_galore
            trim_galore -j 10 --illumina --gzip --basename ${condition}_${rep} --paired $R1 $R2
            wait

            # 运行 hisat2
            hisat2 -p 10 -x $cxl -1 ${condition}_${rep}_val_1.fq.gz -2 ${condition}_${rep}_val_2.fq.gz --dta-cufflinks -S ${condition}_${rep}.sam 2> ${condition}_${rep}.hisat2.log
            wait

            # 运行 samtools
            samtools view -F 4 -q 10 ${condition}_${rep}.sam -o ${condition}_${rep}.bam
            samtools sort ${condition}_${rep}.bam -o ${condition}_${rep}.s.bam
        else
        fi
    done
done
rm *val*
rm *sam
'''
    with open('rna_seq.sh','w') as f:
        f.write(sh_code.format(path=path, cxl=cxl, rna_sampless=rna_samples))
    os.system('sh rna_seq.sh')
def run_ATAC_seq(path, ref, samples):
    sh_code = '''
path=/home/Bioinfoshare/cxl
cxl=/home/Bioinfoshare/cxl/cxlref/CXLgenome.gapfree.v2.0
for i in Lrep1 Lrep2 Lrep3 Drep1 Drep2 Drep3
do
    #trim_galore -j 20 --nextera --gzip --basename $a --paired $path/${a}_R1.fq.gz $path/${a}_R2.fq.gz
    trim_galore -j 20 --nextera --gzip --basename $a --paired $path/${a}_R1.fastq.gz $path/${a}_R2.fastq.gz
    bowtie2 -X 1000 -p 10 -x $ref -1 ${a}_val_1.fq.gz -2 ${a}_val_2.fq.gz -S ${a}.sam 2> ${a}.map.log
    samtools view -Sb -F 4 -q 30 ${a}.sam -o ${a}.u.bam -@ 50
    samtools sort ${a}.u.bam -o ${a}.u.s.bam -@ 50
    samtools rmdup ${a}.u.s.bam ${a}.u.s.r.bam 2> ${a}.PCR.dup
done
for i in R1_s5-9-29_H2KMKCCXY_L8 R2_s5-9-30_H2KCNCCXY_L4 R3_s5-9-31_H2KMKCCXY_L4 B1_s5-8-17_H2KMKCCXY_L5 B2_s5-8-18_H2KMKCCXY_L5 B3_s5-8-19_H2KMKCCXY_L5 F1_s5-9-33_H2KMKCCXY_L4 F2_s5-9-34_H2KMKCCXY_L4 F3_s5-9-35_H2KMKCCXY_L4
do
    #trim_galore -j 20 --nextera --gzip --basename $a --paired $path/${a}_R1.fq.gz $path/${a}_R2.fq.gz
    trim_galore -j 20 --nextera --gzip --basename $a --paired $path/${a}_R1.fastq.gz $path/${a}_R2.fastq.gz
    bowtie2 -X 1000 -p 10 -x $ref -1 ${a}_val_1.fq.gz -2 ${a}_val_2.fq.gz -S ${a}.sam 2> ${a}.map.log
    samtools view -Sb -F 4 -q 30 ${a}.sam -o ${a}.u.bam -@ 50
    samtools sort ${a}.u.bam -o ${a}.u.s.bam -@ 50
    samtools rmdup ${a}.u.s.bam ${a}.u.s.r.bam 2> ${a}.PCR.dup
done
'''
    with open('ATAC_seq.sh','w') as f:
        f.write(sh_code.format(path=path, ref=ref, samples=samples))
    os.system('sh ATAC_seq.sh')
def run_cuffdiff(gtf,path):
    cuffdiff_samples_A= [os.path.join(path, file) for file in cuffdiff_samples_A]
    cuffdiff_samples_B= [os.path.join(path, file) for file in cuffdiff_samples_B]
    sh_code = f'''
path=/home/Bioinfoshare/ChangeAnnoCxl
cxl=/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/CXL_1.build.chr
gtf=/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/CXN.hic.gtf

D1=${path}/Drep1.s.bam
D2=${path}/Drep2.s.bam
D3=${path}/Drep3.s.bam
cuffdiff -o cuffdiff.BvsD -L D,B ${gtf} ${D1},${D2},${D3} B1_s5-8-17_H2KMKCCXY_L5.s.bam,B2_s5-8-18_H2KMKCCXY_L5.s.bam,B3_s5-8-19_H2KMKCCXY_L5.s.bam
cuffdiff -o cuffdiff.FvsD -L D,F ${gtf} ${D1},${D2},${D3} F1_s5-9-33_H2KMKCCXY_L4.s.bam,F2_s5-9-34_H2KMKCCXY_L4.s.bam,F3_s5-9-35_H2KMKCCXY_L4.s.bam
cuffdiff -o cuffdiff.RvsD -L D,R ${gtf} ${D1},${D2},${D3} R1_s5-9-29_H2KMKCCXY_L8.s.bam,R2_s5-9-30_H2KCNCCXY_L4.s.bam,R3_s5-9-31_H2KMKCCXY_L4.s.bam
cuffdiff -o cuffdiff.LvsD -L D,L ${gtf} ${D1},${D2},${D3} Lrep1.s.bam,Lrep2.s.bam,Lrep3.s.bam
#cuffdiff -o cuffdiff.RvsF -L F,R ${gtf} F1_s5-9-33_H2KMKCCXY_L4.s.bam,F2_s5-9-34_H2KMKCCXY_L4.s.bam,F3_s5-9-35_H2KMKCCXY_L4.s.bam R1_s5-9-29_H2KMKCCXY_L8.s.bam,R2_s5-9-30_H2KCNCCXY_L4.s.bam,R3_s5-9-31_H2KMKCCXY_L4.s.bam
#cuffdiff -o cuffdiff.BvsL -L L,B ${gtf} B1_s5-8-17_H2KMKCCXY_L5.s.bam,B2_s5-8-18_H2KMKCCXY_L5.s.bam,B3_s5-8-19_H2KMKCCXY_L5.s.bam Lrep1.s.bam,Lrep2.s.bam,Lrep3.s.bam
    '''
    script_filename = 'cuffdiff.sh'
    with open(script_filename, 'w') as f:
        f.write(sh_code)
    os.system(f'sh {script_filename}')    
def run_cuffnorm(gtf,path,name,cuffnorm_files_A,cuffnorm_files_B):
    sh_code = f'''
path=/home/Bioinfoshare/ChangeAnnoCxl
cxl=/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/CXL_1.build.chr
gtf=/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/CXN.hic.gtf
cuffnorm -o CXL_Cuffnorm -p 30 -L D1,D2,D3,L1,L2,L3,B1,B2,B3,R1,R2,R3,F1,F2,F3 $gtf Drep1.s.bam Drep2.s.bam Drep3.s.bam Lrep1.s.bam Lrep2.s.bam Lrep3.s.bam B1_s5-8-17_H2KMKCCXY_L5.s.bam B2_s5-8-18_H2KMKCCXY_L5.s.bam B3_s5-8-19_H2KMKCCXY_L5.s.bam R1_s5-9-29_H2KMKCCXY_L8.s.bam R2_s5-9-30_H2KCNCCXY_L4.s.bam R3_s5-9-31_H2KMKCCXY_L4.s.bam F1_s5-9-33_H2KMKCCXY_L4.s.bam F2_s5-9-34_H2KMKCCXY_L4.s.bam F3_s5-9-35_H2KMKCCXY_L4.s.bam
    '''
    script_filename = 'cuffnorm.sh'
    with open(script_filename, 'w') as f:
        f.write(sh_code)
    os.system(f'sh {script_filename}')
def cuffdiffget(fpkm_table_file):
    for u in fpkm_table_file:
        dir_name = u.strip().split('/')[-2]
        o = open(f'{dir_name}_diffget.txt','w')
        o.write('geneID\tsample1\tsample2\tvalue_1\tvalue_2\tlog2(fold_change)\tp-value\tq-value\n')
        for i in open(u):#'../cuffdiff.DvsF/...diff'
            i = i.strip()
            if i.startswith('test_id'):
                continue
            table = i.split('\t')
            if float(table[9])>=0.58 and float(table[-2])<=0.05 and table[-1]== 'yes':
                echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"Up"])
            elif float(table[9])<=-0.58 and float(table[-2])<=0.05 and table[-1]=='yes':
                echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"Down"])
            else:
                echo="\t".join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"Ns"])
            o.write(echo+'\n')
cuffdiffget(['/home/Bioinfoshare/ChangeAnnoCxl/cuffdiff.BvsD/gene_exp.diff','/home/Bioinfoshare/ChangeAnnoCxl/cuffdiff.LvsD/gene_exp.diff','/home/Bioinfoshare/ChangeAnnoCxl/cuffdiff.RvsD/gene_exp.diff','/home/Bioinfoshare/ChangeAnnoCxl/cuffdiff.FvsD/gene_exp.diff'])
def pearson_py(fpkm_file,gene_file):
    dic = {}
    gene_names =[]
    def fpkm_files(fpkm_file):
        gene_ids = []
        with open(fpkm_file) as file:#fpkm_table_file
            file.readline()
            for i in file:
                if i.find('tracking_id')>=0:continue
                i=i.strip()
                i_split = i.split('\t')
                gene_ids = i_split[0]
                expression_values = [float(x) if x else 0.0 for x in i_split[1:]]
                dic[gene_ids]=expression_values
    def path_files(gene_file):
        with open(gene_file) as gene_files:
            for u in gene_files:
                if u.find('tracking_id')>=0:continue
                u=u.strip().split('\t')[0]
                gene_names.append(u)
    tflist=[]
    tfdic={}
    with open('/home/Bioinfoshare/ChangeAnnoCxl/RefGenome/tf.txt')as tf:
        for line in tf:
            line=line.strip().split('\t')
            tfid=line[0]
            tftype=line[1]
            tflist.append(tfid)
            tfdic[tfid]=tftype
    def pearson():
        with open(f'Pearson_Correlation.txt', 'w') as output:
            output.write('Gene_ID\tGene_Name\tP_Value\tPearson_Correlation\tTftype\n')  # 写入标题行
            for gene_id_1 in gene_names:
                for gene_id_2, values_2 in dic.items():
                    if gene_id_2 not in tflist: continue
                    if gene_id_1 != gene_id_2:
                        values_1 = dic[gene_id_1]
                        # 计算皮尔逊相关系数和P值
                        pearson_corr, p_value = stats.pearsonr(values_1, values_2)
                        # 写入每一行数据
                        output.write(f'{gene_id_1}\t{gene_id_2}\t{p_value}\t{pearson_corr}\t{tfdic[gene_id_2]}\n')
    fpkm_files(fpkm_file)
    path_files(gene_file)
    pearson()
    def pearson_filtered():
        data_path = f'Pearson_Correlation.txt'
        output_path = f'Pearson_filtered.xlsx'

        data = pd.read_csv(data_path, header=0, sep='\t')
        data_nan = data.dropna()  # Drop rows with missing values

    # Filter based on P-value and correlation
        filtered_data = data_nan[(data_nan['P_Value'] < 0.05) & 
                            ((data_nan['Pearson_Correlation'] > 0.8) | 
                            (data_nan['Pearson_Correlation'] < -0.8))]

    # Add 'Trend' column
        filtered_data['Trend'] = filtered_data['Pearson_Correlation'].apply(lambda x: 'UP' if x > 0.8 else 'DOWN')

    # Write to Excel
        with pd.ExcelWriter(output_path) as writer:
            filtered_data.to_excel(writer, sheet_name='result', index=True)

    pearson_filtered()
pearson_py(fpkm_file=,gene_file=)
def annotation(path_interested_id,path_annotation):
    output_file=open("interstingGeneID.anno.xls","w")
    annotation_dic={}
    gene_ids=[]
    def process_intersted_id(path_interested_id):
        with open(path_interested_id) as file:
            for line in file:
                ids =line.strip().split('-')[0]
                gene_ids.extend(ids)
    def process_annotation(path_annotation):
        with open(path_annotation) as file:
            for line in file:
                line = line.strip()
                if line.find('SeqID')>=0:
                    print(line+'\n')
                else:
                    idWITHannotation= line.split('\t',1)
                    gene_id = idWITHannotation[0].split('.')[0]
                    annotation_dic[gene_id] = idWITHannotation[1]
    process_intersted_id(path_interested_id)
    process_annotation(path_annotation)
    for gene_id in gene_ids:
        output_line = gene_id+'\t'+annotation_dic.get(gene_id,'')
        output_file.write(output_line+'\n')
    output_file.close()
def promoter(path_gff,path_fa):
    def reverses(seq):
        dics = {'A':'T','T':'A','G':'C','C':'G','N':'N','a':'T','t':'A','g':'C','c':'G'}
        a = []
        for i in seq:
            a.append(dics[i])
            reverse=''.join(a[::-1])
        return reverse
    def promoter_site(path_gff):
        with open(path_gff) as gff:
            bed = open('cxl_2k.bed','w')
            for lines in gff:
                if '#'in lines:continue
                if '\n'==lines:continue
                lines=lines.strip().split('\t')
                if lines[2]!='gene':continue
                chr_number = lines[0]
                chr_name = lines[8].split(';')[0].split('=')[1]+'.promoter'
                symbol = lines[6]
                if symbol == '+':
                    start = str(int(lines[3])-2000)
                    end = lines[3]
                elif symbol == '-':
                    start = lines[4]
                    end = str(int(lines[4])+2000)
                out = '\t'.join([chr_number,start,end,chr_name,symbol])+'\n'
                bed.write(out)
    d={}
    def finding_dic(path_fa):
        for i in SeqIO.parse(path_fa,"fasta"):
            id=i.id
            seq=str(i.seq)
            d[id]=seq
    list1=[]
    def orient_id(id_file):
        with open(id_file) as idf:
            for gg in idf:
                gg=gg.strip()
                list1.append(gg)
    def output_result(d):
        with open('cxl_2k.bed') as fa:
            bed_fa = open('cxl_bed.2k.fa','w')
            for line in fa:
                line = line.strip().split('\t')
                if line[3].rsplit('.',1)[0] not in list1:continue
                if line[4] == '+':
                    promoter = d[line[0]][int(line[1]):int(line[2])+1]
                    bed_fa.write('>'+line[3]+'\n'+promoter+'\n')
                else:
                    promoter = d[line[0]][int(line[1]):int(line[2])+1]
                    reverse_promoter = reverses(promoter)
                    bed_fa.write('>'+line[3]+'\n'+reverse_promoter+'\n')
    promoter_site(path_gff)
    finding_dic(path_fa)
    orient_id('/home/Bioinfoshare/cxl/AP.ID.fa.blastout.filter.ID')
    output_result(d)
promoter('/home/Bioinfoshare/cxl/cxlref/CXLgenome.gapfree.v2.0.fasta.all.gff','/home/Bioinfoshare/cxl/cxlref/CXLgenome.gapfree.v2.0.fasta')
'''
RNA-seq.sh 得到*.s.bam文件
cuffdiff得到两组比对结果，脚本为*sh文件，其中包含gene*diff文件，运行python脚本，对该文件编写R，运行得到火山图
cuffnorm数据归一标准处理，得到genes.fpkm_table，在R中运行获得热力图。
*py文件对cuffdiff的结果进行切割，使用python语句（cat /home/LiangQ/cuffdiff.*/gene_exp.diff.* | grep -w Up | cut -f1 | sort | uniq >test.Down.ID.xls ）筛选上下调基因，取基因ID，该结果用来做TBtool的GO富集和GOlevel


cxl pearson 不对要重新跑


"对获得的皮尔逊文件进行处理，取该文件表头，筛选出p_value值<0.05且皮尔逊值>0.8,并根据皮尔逊值的正负判断是正相关还是负相关"

"对*.gff文件进行处理，提取含有“gene”的序列，并对其正反向进行判断，找出该gene的启动子位置信息：正向链的启动子=start-2000；反向链的启动子=stop+2000        该脚本命名为pro.py,得到的文件名为*2k.bed"
对".fa"文件进行处理，建立字典，将gene_name与序列对应起来；再打开"*bed"文件，取出启动子对应序列，并根据其正负进行处理        该脚本存储为promoter.py/TSS.py，输出文件为"*2k.bed.fa"      然后使用meme fimo

'''
'''
对蛋白质进行处理，先下载要与数据对比的参考基因组（一般为拟南芥）--protein.fa或者（https://planttfdb.gao-lab.org/上的蛋白质文件）
再将数据的protein经由itak处理分割，取出tf并和geneid对应上，再将取出的tf与它的序列匹配（前面的protein文件）
1. 建立数据库，makeblastdb -in protein.fa -dbtype prot -parse_seqids

2.做比对，blastp -db protein.fa  -query Your.query.protein.fa -evalue 1e-5 -outfmt 6 -out OutputfileName


基因家族分析，挑出你想做的对象，得到蛋白脂，与拟南芥，番茄等在https://www.genome.jp/tools-bin/clustalw,随后https://espript.ibcp.fr/ESPript/cgi-bin/ESPript.cgi,https://www.ebi.ac.uk/jdispatcher/msa/clustalo做进化树
'''