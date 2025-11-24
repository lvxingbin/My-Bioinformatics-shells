#fpkm,geneid 放到一个文件夹下
import sys
import pandas as pd
import numpy as np
import scipy.stats as stats
def pearsons():
    gene_id = []
    dic = {}
    gene_names =[]
    path_file = input('gene files:')
    fpkm_file = input('fpkm file:')
    def fpkm_files(fpkm_file):
        with open(fpkm_file) as file:#fpkm_file
            file.readline()
            for i in file:
                if i.find('gene')>=0:continue
                i=i.strip()
                i_split = i.split('\t')
                gene_id = i_split[0]
                expression_values = [float(x) if x else 0.0 for x in i_split[1:]]
                dic[gene_id]=expression_values
    def path_files(path_file):#单纯只有gene名的，如果是一整个需要切
        with open(path_file) as gene_files:
            for u in gene_files:
                u=u.strip()
                gene_names.append(u)
    fpkm_files(fpkm_file)
    path_files(path_file)
    with open('Pearson_Correlation.csv','w') as output:
        output.write('Gene_ID\tGene_Name\tP_Value\tPearson_Correlation\n') # 写入标题行
        for gene_id, values in dic.items():
            if gene_id in gene_names:
                for gene_name in gene_names:
                    if gene_id != gene_name:
                    # 计算皮尔逊相关系数和P值
                        pearson_corr, p_value = stats.pearsonr(values, dic[gene_name])
                    # 写入每一行数据
                        output.write(f'{gene_id}\t{gene_name}\t{p_value}\t{pearson_corr}\n')
    def pearson_filitered():
        data = pd.read_csv('Pearson_Correlation.csv',header=0,sep='\t')
        data_nan = data.dropna()
        p_data = data_nan[data_nan['P_Value']<0.05]
        up_data = p_data.loc[p_data['Pearson_Correlation'] > 0.8].copy()  # 再次使用.copy()确保我们有一个副本
        up_data.loc[:, 'Trend'] = 'UP'
        down_data = p_data.loc[p_data['Pearson_Correlation'] < -0.8].copy()  # 再次使用.copy()确保我们有一个副本
        down_data.loc[:, 'Trend'] = 'DOWN'
        with pd.ExcelWriter('Pearson_filitered.xlsx') as writer:
            up_data.to_excel(writer,sheet_name = 'UP',index=True)
            down_data.to_excel(writer,sheet_name = 'DOWN',index=True)
    pearson_filitered()

pearsons()













'''
import os
import sys
import pandas as pd
import scipy.stats as stats
gene_id = []
dic = {}
gene_names =[]
path_file = input('gene files:')
with open('D:\桌面\Linux-python-Test-exam\genes.fpkm_table') as file:
    file.readline()
    for i in file:
        i=i.strip()
        i_split = i.split('\t')
        gene_id = i_split[0]
        expression_values = [float(x) if x else 0.0 for x in i_split[1:]]
        dic[gene_id]=expression_values


with open(path_file) as gene_files:
    for u in gene_files:
        u=u.strip()
        gene_names.append(u)
        
output_path = r'D:\桌面\Linux-python-Test-exam\Pearson.csv'
with open(output_path, 'w') as out:
    out.write('Gene_ID\tGene_Name\tP_Value\tPearson_Correlation\n')  # 写入标题行
    for gene_id, values in dic.items():
        if gene_id in gene_names:
            for gene_name in gene_names:
                if gene_id != gene_name:
                    pearson_corr, p_value = stats.pearsonr(values, dic[gene_name])
                    out.write(f'{gene_id}\t{gene_name}\t{p_value}\t{pearson_corr}\n')
out.close()     
'''