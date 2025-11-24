import sys,os
import collections
current_gene_CDS_count=0
current_gene_id=None
gene_info = collections.defaultdict(lambda:{'gene_length':0,'CDS_length':0,'intron_length':0})
with open('test.gff') as f:
    for line in f:
        cols = line.strip().split('\t')
        if cols[2] =='mRNA':
            current_gene_id = cols[-1].split(';')[0].split('=')[1]
            gene_info[current_gene_id]['gene_length'] = int(cols[4])-int(cols[3])+1
            gene_info[current_gene_id]['CDS_starts'] = []
            gene_info[current_gene_id]['CDS_ends'] = []
        elif cols[2] =='CDS':
            CDS_starts=int(cols[3])
            CDS_ends =int(cols[4]) 
            CDS_lenth = CDS_ends-CDS_starts+1
            gene_info[current_gene_id]['CDS_length']+=CDS_lenth
            gene_info[current_gene_id]['CDS_starts'].append(CDS_starts)
            gene_info[current_gene_id]['CDS_ends'].append(CDS_ends)
            if len(gene_info[current_gene_id]['CDS_starts']) > 1:
                intron_start = gene_info[current_gene_id]['CDS_ends'][-2]
                intron_end = gene_info[current_gene_id]['CDS_starts'][-1]
                intron_length = intron_end - intron_start - 1
                if intron_length > 0:
                    gene_info[current_gene_id]['intron_length'] += intron_length
with open('gene_info.txt','w') as o:
    o.write('Gene ID\tGene length\tCDS_length\tintron_length\n')
    for gene_id ,info in gene_info.items():
        o.write(f'{gene_id}\t{info['gene_length']}\t{info['CDS_length']}\t{info['intron_length']}\n')



            
        
        