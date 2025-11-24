import os
import subprocess
count = 0
file_name = []
path_name=[]
all_path = []
path = '/home/LiangQ/Liang/'
shell_name = 'bw.0.1.sh'
path_name = os.listdir(path)
for i in path_name:
    if i.endswith('.s.bam'):
        file_name.append(i)

o=open("work.sh","w")

for u in file_name:
#    path_join = path+u
 #   print(path_join)
    print(u)
    path_join = os.path.join(path, u)
    print(path_join)
    out="sh bw.0.1.sh"+' '+path_join
    o.write(out+"\n")
print('close')