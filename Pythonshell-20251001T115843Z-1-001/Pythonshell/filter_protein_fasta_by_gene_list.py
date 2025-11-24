import tqdm

o = open('B:\\4.3Y\\gwhbazf_other_function.fa', 'w')
dic = {}
current_key = None
sequences = {}

with open('B:\\4.3Y\\result.txt') as file:
    for line in file:
        line = line.strip().split('\t')
        gene_id0=line[0]
        gene_id1 = line[1]
        types = line[2]
        dic[gene_id1] = f'{gene_id0}\t{types}'
        sequences[gene_id1] = ''

with open('D:\\桌面\\GWHBAZF00000000.Protein.faa') as pro:
    for line in tqdm.tqdm(pro, desc='Processing'):
        line = line.strip()
        if line.startswith('>'):
            if current_key and sequences[current_key]:
                o.write(f'>{current_key}\t{dic[current_key]}\n{sequences[current_key]}\n')
            current_key = None
            for key in dic:
                if key in line:
                    current_key = key
                    break
            sequences[current_key] = ''
        else:
            if current_key:
                sequences[current_key] += line

    if current_key and sequences[current_key]:
        o.write(f'>{current_key}\t{dic[current_key]}\n{sequences[current_key]}\n')

o.close()