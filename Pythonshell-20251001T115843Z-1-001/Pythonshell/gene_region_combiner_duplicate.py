import os,sys
import collections
dic=collections.defaultdict(dict)
o=open('lr.txt','w')
with open('/home/Bioinfoshare/3.28datas/compare.bed') as file:
    for line in file:
        line=line.strip().split('\t')
        gene_info =line[3].split('-') 
        gene_id = '-'.join(gene_info[0:2])
        if 'left' in gene_info[2]:
            dic[gene_id]['gene_left'] = gene_info[2]
            dic[gene_id]['start_site']=line[1]
        if 'right' in gene_info[2]:
            dic[gene_id]['gene_right'] = gene_info[2]
            dic[gene_id]['end_site']=line[2]
        dic[gene_id].update({'trend':line[5],'chr':line[0]})
    for key,value in dic.items():
        if value.get('gene_left') and value.get('gene_right'):                
            o.write(f"{key}\t{value['gene_left']}\t{value['gene_right']}\t{value['start_site']}\t{value['end_site']}\t{value['trend']}\t{value['chr']}\n")
o.close()
