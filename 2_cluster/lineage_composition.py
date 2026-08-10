# %%
from tqdm import tqdm
from datetime import datetime
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
# %%
seqs = {}
with open('./tem_result/sample_origin_mafft_normal_maffted.fasta',encoding='utf-8', errors='replace')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            seqs[tem_name] = tem_seq
            tem_name = line.split('|')[2]
            tem_seq = ''
        else:
            tem_seq += line
seqs[tem_name] = tem_seq
seqs.pop('')
# %%
data = pd.read_csv('./meta_data.csv')
data = data[data['Accession ID'].isin(seqs)]
ids = list(data['Accession ID'])
lineages = list(data['Lineage'])
region = list(data['Location'])
id_to_lineage = {}
for i in tqdm(range(len(ids))):
    if pd.notna(ids[i]) and ids[i].startswith('EP'):
        id_to_lineage[ids[i]] = lineages[i]
# %%
abnormal = []
seqs_to_group = {}

group_lineage = {}
group_num = 1
with open('./tem_result/mcl_result//out.I100') as file:
    for line in file:
        strains = line.strip('\n').split('\t')
        if len(strains) > 100:
            group_lineage[group_num] = {}
            for i in strains:
                if i not in abnormal:
                    seqs_to_group[i] = group_num
                    if i in id_to_lineage:
                        group_lineage[group_num][id_to_lineage[i]] = group_lineage[group_num].get(id_to_lineage[i],0) + 1
            group_num += 1
            print(group_num-1,len(strains))
# %%

# %%
lineage_list = []
seq_num_list = []
seq_prpotion_list = []
cluster_num_list = []
for i in range(1,group_num):
    sorted_list = sorted(group_lineage[i].items(), key=lambda x: x[1], reverse=True)
    print(i,sum((group_lineage[i].values())))
    b= 0
    seq_num = 0
    for m,n in dict(sorted_list).items():
        lineage_list.append(m)
        seq_num_list.append(n)
        a=  0
        for j in id_to_lineage.values():
            if j == m:
                a += 1
        print(m,n,a,n/a)
        seq_prpotion_list.append(n/a)
        seq_num += n
        b += 1
        cluster_num_list.append(i)
        if n<10:
            break
    print()

# %%
cluster = []
lineage = []
lineage_propostion = []
cluster_composition = []

order_number =[3,5,7,6,4,1,2]
for i in order_number:
    sorted_list = sorted(group_lineage[i].items(), key=lambda x: x[1], reverse=True)
    totol_seq_num = sum(group_lineage[i].values())
    cummulated_seq_num = 0
    for m,n in dict(sorted_list).items():
        if cummulated_seq_num > 0.5 * totol_seq_num:
            break
        if m != 'Unassigned':
            cummulated_seq_num += n
            cluster.append(i)
            lineage.append(m)
            cluster_composition.append(round(cummulated_seq_num / totol_seq_num,2))
            lineage_num = 0
            for j in id_to_lineage.values():
                if j == m:
                    lineage_num += 1
            lineage_propostion.append(round(n/lineage_num,2)) 

c = {
    'cluster' :cluster,
    'lineage' :lineage,
    'lineage_propostion':lineage_propostion,
    'cluster_composition':cluster_composition
}

c = pd.DataFrame(c)

c.to_csv('cluster_composition.csv',index = False)