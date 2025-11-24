import sys,os
import pandas as pd
dim1 = []
dim2 = []
with open('D:\桌面\工作日志\currencies\pearson_filitered_维度1_up.txt') as up_1,open('D:\桌面\工作日志\currencies\pearson_filitered_维度2_up.txt')as up_2,open('D:\桌面\工作日志\currencies\pearson_filitered_维度1_down.txt')as down_1,open('D:\桌面\工作日志\currencies\pearson_filitered_维度2_down.txt')as down_2,open('D:\桌面\工作日志\currencies\data.txt')as data,open('D:\\桌面\\工作日志\\currencies\\all_data.txt','w')as o:
    o.write('gene_id\tgene_name\tP_value\tPearson_Correlation\tTrend\tSeeding\tRoot\tStem\tTleaf4\tTleaf10\tUleaf10\ttype\n')       
    datafram = {}
    all = []
    for up1 in up_1:
        if up1.find('Gene')>=0:continue
        up1 = up1.strip().split('\t',1)  
        up1_value = up1[1]
        dim1.append(up1_value)
        all.append(up1_value)
    for down1 in down_1:     
        if down1.find('Gene')>=0:continue       
        down1 = down1.strip().split('\t',1)
                
        down1_value = down1[1]
        dim1.append(down1_value)
        all.append(down1_value)
    for up2 in up_2:
        if up2.find('Gene')>=0:continue
        up2 = up2.strip().split('\t',1)
        up2_value = up2[1]
        dim2.append(up2_value)
        all.append(up2_value)
    for down2 in down_2:     
        if down2.find('Gene')>=0:continue       
        down2 = down2.strip().split('\t',1)
        down2_value = down2[1]
        dim2.append(down2_value)
        all.append(down2_value)
    for d in data:
        if d.find('Gene_ID')>=0:continue
        if d.find('TRINITY_DN9406_c0_g1')>=0:continue
        if d.find('TRINITY_DN7309_c0_g1')>=0:continue
        d = d.strip().split('\t')
        d_id = d[0]
        d_value = d[1:6]
        datafram[d_id]=d_value
    dim1s = 'dim1'
    dim2s = 'dim2'
    for i in all:
        ii = i.strip().split('\t')[1]
        value = datafram[ii]
        if i in dim2 and i in dim1:
            o.write(f'{i}\t{value}\tboth\n')
        elif i in dim1 and i not in dim2: 
            o.write(f'{i}\t{value}\t{dim1s}\n')
        elif i in dim2 and i not in dim1:
            o.write(f'{i}\t{value}\t{dim2s}\n')
            both = 'both'
        for i in all:
            ii = i.strip().split('\t')[1]
            value = datafram[ii]
            if i in dim2 and i in dim1:
                o.write(f'{i}\t{value}\t{both}\n')
            elif i in dim1 and i not in dim2: 
                o.write(f'{i}\t{value}\t{dim1s}\n')
            elif i in dim2 and i not in dim1:
                o.write(f'{i}\t{value}\t{dim2s}\n')
            
#def func():
    '''寻找既属于维度1的数据又属于维度2的数据,寻找仅属于维度1的数据,寻找仅属于维度2的数据'''

    
        











    
    
    
    
    
    
    
    





    '''
list1 = []
list2 = []
with open('D:\桌面\工作日志\currencies\pearson_filitered_维度1_down.txt') as yi:
    for i in yi:
        
        if i.find('Gene_ID')>=0:continue
        i = i.strip().split('\t')
        gene_id1 =i[1]
        gene_name1 =i[2]
        list1.append(gene_name1)  
with open('D:\桌面\工作日志\currencies\pearson_filitered_维度2_down.txt') as er:
    for u in er:
        
        if u.find('Gene_ID')>=0:continue
        u = u.strip().split('\t')
        gene_id2 =u[1]
        gene_name2 =u[2]
        list2.append(gene_name2)
with open('D:\桌面\工作日志\currencies\pearson_filitered_交集_down.txt','w') as o:
    single_1=[]
    single_2 = []
    for a in list1:
        for b in list2:
            if a==b:
                o.write(f'{a}\n')

            if a!=b:
                
                single_1.append(a)
                single_2.append(b)
    single_1_unic = list(set(single_1))
    single_2_unic = list(set(single_2))

with open('D:\桌面\工作日志\currencies\single_down_.txt','w') as opens,open('D:\桌面\工作日志\currencies\pearson_filitered_交集_down.txt') as up:
    opens.write('single_down_1\n')
    for ii in single_1_unic:
        
        opens.write(f'{ii}\n')
    opens.write('single_down_2\n')
    for uu in single_2_unic:
        
        opens.write(f'{uu}\n')
    opens.write('co_down\n')
    for pp in up:
        
        opens.write(f'{pp}\n')
'''