output_file=open("interstingGeneID.anno.xls","w")
annotation_dic={}
gene_ids=[]
path_interested_id = input('please enter your interesID:')
path_annotation = input('please enter your annotation:')
def process_intersted_id(path_interested_id):
    with open(path_interested_id) as file:
        for line in file:
            ids =line.strip().split(',')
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