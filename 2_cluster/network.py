# %%
import pandas as pd

data = pd.read_csv('./tem_result//rf.abc',sep = '\t')
groups = {}
a = 1
with open('./tem_result/mcl_result/out.I100') as file:
    for line in file:
        strains = line.strip('\n').split('\t')
        if len(strains) > 100:
            print('------',len(strains))
            for i in strains:
                groups[i] = a
            a += 1

# %%
group_a = []
group_b = []

for i in data['strain_a']:
    if i in groups:
        group_a.append(groups[i])
    else:
        group_a.append('')
        print(1)
        
for i in data['strain_b']:
    if i in groups:
        group_b.append(groups[i])
    else:
        group_b.append('')
data['group_a'] = group_a
data['group_b'] = group_b
data = data[data['group_a']!= '']
data = data[data['group_b'] != '']

data.to_csv('./tem_result/rf_network.csv',index = None)
