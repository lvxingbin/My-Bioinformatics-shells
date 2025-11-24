import os,sys
import collections
o=open('lr.txt','w')
dic = collections.defaultdict(dict)
with open('B:\\RS\\3.28datas\\24782502\\compare.bed') as file:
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
            #if value['start_site']< value['end_site']:
            start = value['start_site']
            end=value['end_site']
            #else:
                #start=value['end_site']
                #end=value['start_site']
            o.write(f"{key}\t{value['gene_left']}\t{value['gene_right']}\t{start}\t{end}\t{value['trend']}\t{value['chr']}\n")
o.close()