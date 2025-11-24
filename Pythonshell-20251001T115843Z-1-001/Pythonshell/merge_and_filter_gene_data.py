import os

# 设置文件路径B:\RS\cxl
txt_folder = 'B:\\RS\\cxl\\datas\\degs\\txt\\'  # 存放要合并的txt文件的文件夹路径
output_txt = 'B:\\RS\\cxl\\datas\\degs\\degenes.txt'  # 输出的txt文件路径
filter_file = 'B:\\RS\\cxl\\tf.txt'  # 筛选条件文件路径
dic={}
# 读取筛选条件文件
'''
filter_data = []
with open(filter_file) as f:
    for line in f:
        if line.startswith('A'):
            line = line.strip().split('\t')
            gene_names = line[0]
            gene_function = line[1]
            dic[gene_names]=gene_function
            #filter_data.append((gene_names, gene_function))
'''
o=open(output_txt, 'w')
merge_data = []
for filename in os.listdir(txt_folder):
    if filename.endswith('.txt'):
        filepath = os.path.join(txt_folder, filename)
        with open(filepath) as f:
            for lines in f:
                lines=lines.strip().rsplit('\t',1)
                if 'Gene' in lines:continue
                trend=lines[1]
                info=lines[0]
                if trend=='Ns':continue
                o.write(f'{info}\t{trend}\n')

            # 根据筛选条件选择符合条件的行
            
                    #if any (gene_name.startswith(gene_names) for gene_names, _ in filter_data):
                        ##types=dic[line]
                        #line=f'{line}\t{types}'
                        #filtered_lines.append(line)



print("合并完成！")