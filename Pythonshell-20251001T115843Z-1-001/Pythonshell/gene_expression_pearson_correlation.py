import os,sys
import pandas as pd
import scipy.stats as stats
gene_id = []
dic = {}
gene_names =[]
path_file = input('gene files:')
out = open('genes.fpkm_tracking.txt.Pearson.csv','w')
with open('D:\桌面\Linux-python-Test-exam\genes.fpkm_table') as file:
    for i in file:
        i.strip()
        i_split = i.split('\t',1)
        if i.find("track") >=0:continue
        gene_id.append(i_split[0]) 
        dic[i_split[0]]=list(map(float,i_split[1].split('\t')))      


def CalPCC(geneID):
    tmp={}
    tmpname = str(geneID) + ".outPCC.txt"
    outTMP = open("%s"%tmpname,"w")
    for i in l:
        k1= geneID #GmNINa
        k2=i
        if k1 != k2:
                tmp[k1]=d[k1]
                tmp[k2]=d[k2]
        #print tmp
                df=pd.DataFrame(tmp)
                tmpd=stats.pearsonr(df[k1],df[k2])
                outTMP.write(k1+"\t"+k2+"\t"+str(tmpd[0])+"\t"+str(tmpd[1])+"\n")
        tmp.clear()
    outTMP.close()

with open('gene_files.txt') as flie2:
    for idd in flie2:
        idd=idd.strip()
        CalPCC(idd)




    
    #return 






    next(file)
    with open(path_file) as gene_files:
        for i in file:
            i.strip()
            i_split = i.split('\t',1)
            if i.find("track") >=0:continue
            gene_id.append(i_split[0]) 
            dic[i_split[0]]=list(map(float,i_split[1].split('\t')))
        for u in gene_files:
            u = u.strip()
            
            gene_names = u.split('\n')
            
            
        data ={}
        for id in gene_id:#id是fpkm中的，name是要找的
            for names in gene_names:
                if id != names:
                    
                    if isinstance(names, list):
                        name_key = tuple(filter(None,names))  # 将列表转换为元组以便作为字典键使用
                    else:
                        name_key = names

                    if name_key in dic:
                        data[name_key] = dic[name_key]
                    
                    data[id] = dic[id]
                    df = pd.DataFrame(data)
                    
                    pearson = stats.pearsonr(df[name_key],df[id])
                    out.write(id+'\t'+names+str(pearson[1])+str(pearson[0])+'\n')
                    data.clear()