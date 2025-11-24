with open('B:\\RS\\cxl\\datas\\co-exp\\Hotplot\\genes.fpkm_table') as fp:
    dic={}
    for line in fp:
        if 'tracking' in line:continue
        gene_id=line.strip().split('\t')[0]
        gene_info=line.strip().split('\t',1)[1:]
        dic[gene_id]=gene_info
o=open('B:\\RS\\cxl\\datas\\deg\\tf_norm.txt','w')
o.write('tracking_id\ttype\tB1_0\tB2_0\tB3_0\tF1_0\tF2_0\tF3_0\tR1_0\tR2_0\tR3_0\tL1_0\tL2_0\tL3_0\tD1_0\tD2_0\tD3_0\n')
with open('B:\\RS\\cxl\\datas\\deg\\deg-tf_protein.txt')as out:#cuffdiff的结果
    for i in out:
        i=i.strip()
        id=i.split('\t')[0]
        for keys,values in dic.items():
            if id  in keys:
                gene_values = '\t'.join(str(v) for v in values)
                o.write(f'{i}\t{gene_values}\n')
o.close()
