
output=open("interstingGeneID.anno.xls","w")
dic={}
ll=[]
with open(r'B:\RS\UPDOWN\test1.txt') as o:
    for a in o:
        a =a.strip().split(',')
        for a1 in a:
            ll.append(a1)
with open(r'B:\RS\UPDOWN\Torenia_fournieri.all_annotation.xls') as i:
    for b in i:
        b = b.strip()
        if b.find('SeqID')>=0:
            print(b+'\n')
        else:
            b1 = b.split('\t',1)
            ID = b1[0].split('.')[0]
            dic[ID] = b1[1]

for c in ll:
    out = dic[c]
    outtext = c+'\t'+out
    output.write(outtext+'\n')
