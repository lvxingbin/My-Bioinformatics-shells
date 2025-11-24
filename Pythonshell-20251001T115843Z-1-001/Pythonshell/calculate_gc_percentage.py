output_file=open("1.xls","w")
id=[]
reads=[]
alpha_dic={}
with open('B:\\RS\\scaffold.fa') as file:
    file_split=file.read().strip().split('>')
    for fragment in file_split:
        if 'scaffold'in fragment :
            print(fragment+'\t')
            fragment_lines = fragment.split('\n')
            scaf_id = fragment_lines[0]
            sequence = ''.join(fragment_lines[1:])
            id.append(scaf_id)
            reads.append(sequence)
            alpha_dic[scaf_id]=sequence
    for scaf_id in alpha_dic:
        lenth = len(alpha_dic[scaf_id])
        reads_count = alpha_dic[scaf_id].count('G')+alpha_dic[scaf_id].count('C')
        GC = round(reads_count/lenth*100,2)
        out = f"{scaf_id}\t{lenth}\t{GC}%"
        output_file.write(out+'\n')