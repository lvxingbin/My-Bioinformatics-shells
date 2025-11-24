import sys,os
import pandas as pd
import numpy as np
data = pd.read_csv('Pearson.csv',header=0,sep='\t')
data_nan = data.dropna()
p_data = data_nan[data_nan['P_Value']<0.05]
up_data = p_data[p_data['Pearson_Correlation']>0.8]
up_data['Trend'] = 'UP'
down_data = p_data[p_data['Pearson_Correlation']<-0.8]
down_data['Trend'] = 'DOWN'

with pd.ExcelWriter('Pearson_filitered.xlsx') as writer:
    up_data.to_excel(writer,sheet_name = 'UP',index=True)
    down_data.to_excel(writer,sheet_name = 'DOWN',index=True)
'''

def pearson_filitered(path):
    data = pd.read_csv(path,header=0,sep='\t')
    data_nan = data.dropna()
    p_data = data_nan[data_nan['P_Value']<0.05]
    up_data = p_data[p_data['Pearson_Correlation']>0.8]
    up_data['Trend'] = 'UP'
    down_data = p_data[p_data['Pearson_Correlation']<-0.8]
    down_data['Trend'] = 'DOWN'
    with pd.ExcelWriter('Pearson_filitered.xlsx') as writer:
        up_data.to_excel(writer,sheet_name = 'UP',index=True)
        down_data.to_excel(writer,sheet_name = 'DOWN',index=True)
'''