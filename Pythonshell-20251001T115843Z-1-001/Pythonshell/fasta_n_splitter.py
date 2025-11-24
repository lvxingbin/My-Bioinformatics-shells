import os,sys
import collections
local_list=collections.defaultdict(list)
left=open('divid.fa','w')
number=0
gene_id=''
with open('/home/Bioinfoshare/3.28datas/seq_N.fa') as file:
    for line in file:
        
        if '>' in line:
            line=line.strip()
            gene_id=line
            if line != gene_id:
                number =0
            else:
                number+=1
        else:
            sequence = line
            left_site=sequence.find('N')
            right_site=sequence.rfind('N')+1
            left_sequence = sequence[0:left_site]
            right_sequence=sequence[right_site:]
            left.write(f'{gene_id}-{number:03d}-left\n{left_sequence}\n')
            left.write(f'{gene_id}-{number:03d}-right\n{right_sequence}')
