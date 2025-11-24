
with open(r'D:\桌面\OutputfileNams.txt') as re:
    dic={}
    for line in re:
        line=line.strip().split('\t')
        number = line[0].split('.')[1].split('-')[0]
        if number=='1':
            types=line[0].split('.')[1].split('-')[1]
            aid=line[0].split('.')[0]
            gid=line[1].split('-')[0]
            dic[aid]=f'{gid}-{types}'
    o=open(r'D:\桌面\cxl-TF_binding.meme','w')
    with open(r'B:\RS\cxl\fundermantal\Ath_TF_binding_motifs.meme') as me:
        for i in me:
            if 'MOTIF' not in i:
                i = ' '.join(i.strip())
                o.write(f'{i}\n')
            else:
                i=i.strip().split(' ')
                Aid=i[1]
                mx=i[2]
                if Aid in dic:
                    o.write(f'MOTIF {dic[Aid]} {mx}\n')
                else:
                    o.write(' '.join(i) + '\n')
o.close()