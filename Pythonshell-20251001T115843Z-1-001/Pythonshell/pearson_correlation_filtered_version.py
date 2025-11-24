
import sys
import pandas as pd
import numpy as np
import scipy.stats as stats
genes_id = []
dic = {}
gene_names = []

    
    
with open('D:\桌面\工作日志\currencies\维度1.txt','r') as file:#fpkm_file
    for i in file:
        if i.find('gene')>=0:continue
        i=i.strip()
        i_split = i.split('\t')
        gene_id = i_split[0]
        genes_id.append(i_split[0])
        expression_values = [float(x.strip()) if x.strip() else 0.0 for x in i_split[1:4]]
        dic[gene_id]=expression_values
    def path_files():
        gene_files = open('D:\桌面\工作日志\currencies\维度1.txt','r')
        for u in gene_files:
            u=u.strip().split('\t')[0]
            gene_names.append(u)
    path_files()
with open('D:\桌面\工作日志\currencies\Pearson_Correlation1.csv','w') as output:
    output.write('Gene_ID\tGene_Name\tP_Value\tPearson_Correlation\n') # 写入标题行
    for gene_id, values in dic.items():
        if gene_id in gene_names:
            for  gene_name in gene_names:
                if gene_id != gene_name:
                    if gene_id =='TRINITY_DN9406_c0_g1' or gene_id == 'TRINITY_DN7309_c0_g1':
                    # 计算皮尔逊相关系数和P值
                        pearson_corr, p_value = stats.pearsonr(values, dic[gene_name])
                    # 写入每一行数据
                    
                        output.write(f'{gene_id}\t{gene_name}\t{p_value}\t{pearson_corr}\n')
                    else:
                        continue
data = pd.read_csv('D:\桌面\工作日志\currencies\Pearson_Correlation1.csv',header=0,sep='\t')
data_nan = data.dropna()
p_data = data_nan[data_nan['P_Value']<0.05]
up_data = p_data.loc[p_data['Pearson_Correlation'] > 0.8].copy()  
up_data.loc[:, 'Trend'] = 'UP'

down_data = p_data.loc[p_data['Pearson_Correlation'] < -0.8].copy()  
down_data.loc[:, 'Trend'] = 'DOWN'

with pd.ExcelWriter('D:\桌面\工作日志\currencies\pearson_filitered_维度1.xlsx') as writer:
    up_data.to_excel(writer,sheet_name = 'UP',index=True)
    down_data.to_excel(writer,sheet_name = 'DOWN',index=True)



