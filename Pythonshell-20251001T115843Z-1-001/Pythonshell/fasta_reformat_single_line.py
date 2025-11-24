
input_file = r'D:\下载\rice.fas'
output_file = r'D:\下载\ricen.fas'

# 创建一个空字典来存储数据
data_dict = {}

# 读取输入文件并构建字典
with open(input_file, 'r') as f:
    for line in f:
        if '>'in line:
            key = line
            data_dict[key] = ''
        else:
            data_dict[key] += line.strip('\n')

# 将字典中的数据写入输出文件
with open(output_file, 'w') as f:
    for key, value in data_dict.items():
        f.write(f'{key}{value}\n')
