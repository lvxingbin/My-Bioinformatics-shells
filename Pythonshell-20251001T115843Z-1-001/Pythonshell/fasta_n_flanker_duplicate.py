import os,sys
from tqdm import tqdm
from itertools import groupby
from collections import defaultdict
from Bio import SeqIO
dic={}
number=50
data=open('B:\\RS\\3.28datas\\24782502\\t.fasta')
for i in tqdm(SeqIO.parse(data,'fasta'),desc='dic',leave=True):
	gene_id=i.id
	sequence=str(i.seq)
	dic[gene_id]=sequence
local_seq_dic = defaultdict(list)
for key, values in tqdm(dic.items(), desc="Processing sequences with 'N'", leave=True, unit='s'):
    n_site=[]
    if 'N' in values:
        index_offset = 0
        for k, g in groupby(values):
            group_list = list(g)
            group_length = len(group_list)
            if k == 'N':
                start = index_offset
                end = start + group_length
                n_site.append((start, end))
            index_offset += group_length
        for start, end in n_site:
            seq_start = max(start - number, 0)
            seq_end = min(end + number, len(values))
            seq = values[seq_start:seq_end]
            local_seq_dic[key].append(seq)
with open('seq_N.txt','w') as o :
    o.write(f'count:{len(local_seq_dic)}\n')
    for a,b in local_seq_dic.items():
        for u in b:
            o.write(f'{a}\n{u}\n')