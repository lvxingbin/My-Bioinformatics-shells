import os,sys
with open()as file:
    o=open('.bed','w')
    for line in file:
        line=line.strip()
        if 'gene'in line:
            line=line.split('\t')
            chrID = line[0]
            start = line[3]
            end = line[4]
            geneid= line[8].split(';')[0].split('=')[1]
            trend= line[6]
            o.write(f'{chrID}\t{start}\t{end}\t{geneid}\t{trend}\n')
    o.close()
