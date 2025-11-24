import sys
o = open(sys.argv[2],'w')

o.write('geneID\tsample1\tsample2\tvalue_1\tvalue_2\tlog2(fold_change)\tp-value\tq-value\n')
for i in open(sys.argv[1]):
    i = i.strip()
    if i.startswith('test_id'):
        continue
    table = i.split('\t')
    if float(table[9])>=0.58 and float(table[-2])<=0.05 and t[-1]== 'yes':
        echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"Up"])
    elif float(table[9])<=0.58 and float(table[-2]<=0.05 and table[-1]=='yes'):
        echo = '\t'.join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"down"])
    else:
        echo="\t".join([table[2],table[4],table[5],table[7],table[8],table[9],table[-3],table[-2],"NS"])
    o.write(echo+'\n')