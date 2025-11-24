import sys,os
import pandas as pd
def reverses(seq):
    dic = {'A':'T','T':'A','G':'C','C':'G','N':'N'}
    a = []
    for i in seq:
        a.append(dic[i])
    return ''.join(a[::-1])
def promoter_site():
    with open('D:\\桌面\\Linux-python-Test-exam\\CXN.hic.gff') as gff:
        bed = open('CXL_bed.2k','w')
        for line in gff:
            line.strip()
            lines = line.split('\t')
            if lines[2]!='gene':
                continue
            chr_number = lines[0]
            chr_name = lines[8].split(';')[0].split('=')[1]+'.promoter'
            symbol = lines[6]
            if symbol == '+':
                start = str(int(lines[3])-2000)
                end = lines[4]
            elif symbol == '-':
                start = lines[4]
                end = str(int(lines[4])+2000)
            out = '\t'.join([chr_number,chr_name,start,end,symbol])+'\n'
            bed.write(out)
promoter_site()
def finding_dic():
    with open('D:\\桌面\\Linux-python-Test-exam\\CXL_1.build.chr.fa') as chr:
        dic = {}
        for line in chr:
            line = line.strip()
            if line.startswith('>'):
                chr_id = line[1:]
                chr_reads = ''
            else:
                chr_reads =chr_reads+line
                dic[chr_id]=chr_reads
    return dic
dic = finding_dic()
def output_result(reverses, dic):
    with open('CXL_bed.2k') as fa:
        bed_fa = open('CXL_bed.2k.fa','w')
        for line in fa:
            line = line.strip()
            line = line.split('\t')
            if line[4] == '+':
                promoter = dic[line[0]][int(line[2]):int(line[3])]
                bed_fa.write('>'+line[1]+'\n'+promoter+'\n')
            else:
                promoter = dic[line[0]][int(line[2]):int(line[3])]
                reverse_promoter = reverses(promoter)
                bed_fa.write('>'+line[1]+'\n'+reverse_promoter+'\n')
output_result(reverses, dic)


