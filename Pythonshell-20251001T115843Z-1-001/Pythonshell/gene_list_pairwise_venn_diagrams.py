import matplotlib.pyplot as plt
from matplotlib_venn import venn2

# 定义文件路径
file_paths = [
    'B:\\RS\\cxl\\Pearson和go\\Go\\down\\BD_down.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\down\\FD_down.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\down\\LD_down.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\down\\RD_down.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\up\\BD_up.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\up\\FD_up.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\up\\LD_up.txt',
    'B:\\RS\\cxl\\Pearson和go\\Go\\up\\RD_up.txt'
]

# 创建字典以保存结果
venn_data = {}

# 绘制每次对比的Venn图
for i in range(len(file_paths)-1):
    for j in range(i+1, len(file_paths)):
        file_path_1 = file_paths[i]
        file_path_2 = file_paths[j]

        # 获取各自的标签和方向
        label_1 = file_path_1.split('\\')[-1].split('_')[0]
        direction_1 = file_path_1.split('\\')[-2]
        label_2 = file_path_2.split('\\')[-1].split('_')[0]
        direction_2 = file_path_2.split('\\')[-2]

        # 读取数据
        data_1 = set(open(file_path_1, 'r').read().splitlines())
        data_2 = set(open(file_path_2, 'r').read().splitlines())

        # 计算并集和交集
        intersection = data_1.intersection(data_2)
        union = data_1.union(data_2)
        only_in_1 = data_1 - data_2
        only_in_2 = data_2 - data_1

        # 保存数据
        venn_data[label_1 + '_' + label_2] = {
            'intersection': intersection,
            'union': union,
            'only_in_1': only_in_1,
            'only_in_2': only_in_2
        }

        # 绘制Venn图
        venn_name = '{}_{}_{}_{}'.format(label_1, direction_1, label_2, direction_2)
        venn_set_labels = (label_1 + ' ' + direction_1, label_2 + ' ' + direction_2)

        venn_result = venn2(subsets=(len(only_in_1), len(only_in_2), len(intersection)), set_labels=venn_set_labels)
        plt.title(venn_name)
        plt.savefig('B:\\RS\\cxl\\Pearson和go\\Go\\{}.png'.format(venn_name), dpi=300, bbox_inches='tight')
        plt.close()

        print('{}: 交集大小={}，并集大小={}'.format(venn_name, len(intersection), len(union)))

print('Venn图绘制完成')
with open('B:\\RS\\cxl\\Pearson和go\\Go\\result.csv', 'w',) as f:
    f.write(f'Venn图名称,交集大小,并集大小,仅存在于第一个文件中的数据,仅存在于第二个文件中的数据,并集的数据\n')
    for venn_name, data in venn_data.items():
        f.write(f"{venn_name},{len(data['intersection'])},{len(data['union'])},{data['only_in_1']},{data['only_in_2']},{data['union']}\n")