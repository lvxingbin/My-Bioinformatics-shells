import os
import collections
from tqdm import tqdm
from Bio import SeqIO
dic = collections.defaultdict(lambda: {'start': [], 'end': []})
dic_fa = {}
o = open('lr+_result.txt', 'w')

with open('B:\\RS\\3.28datas\\24782502\\lr.txt') as file:
    for line in tqdm(file, desc="Parsing lr_+.txt"):
        if '+' in line:
            line = line.strip().split('\t')
            gene_info = line[0]
            gene_id = gene_info.split('-')[0]
            start_site = line[3]
            end_site = line[4]
            dic[gene_id]['start'].append(int(start_site))
            dic[gene_id]['end'].append(int(end_site))

id = None
with open('B:\\RS\\3.28datas\\24782502\\final_genome.fasta') as fa:
    for i in tqdm( SeqIO.parse(fa,"fasta"), desc="Reading final_genome.fasta"):
        id=i.id
        seq=str(i.seq)
        dic_fa[id]=seq
            

for key, values in tqdm(dic.items(), desc="Writing results"):
    for a,b in tqdm(dic_fa.items(), desc="Writing results"):
        if key == a:
            starts = values['start']
            ends = values['end']
            for start,end in zip(starts,ends):
                sequence = b[start:end+1]
                o.write(f"{key}\t{start}\t{end}\t{sequence}\n")

o.close()
