# %%
from tqdm import tqdm
from datetime import datetime
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib as mpl

import statistics

# %%
def format_date(input_date):
    try:
        parsed_date = datetime.strptime(input_date, '%Y-%m-%d')
        if datetime(2019, 12, 1) <= parsed_date <= datetime(2024, 12, 31):
            formatted_date = parsed_date.strftime('%Y-%m')
            return formatted_date
        else:
            return ''
    except ValueError:
        return ''
# %%
def get_cluster(file_name,id_to_lineage,threshold):
    '''
    读取MCL，返回一个seqs_to_group, group_lineage
    '''
    seqs_to_group = {}
    group_lineage = {}
    group_num = 0
    with open(file_name) as file:
        for line in file:
            strains = line.strip().split('\t')
            if len(strains) > threshold:
                group_num += 1
                group_lineage[group_num] = {}
                for i in strains:
                    seqs_to_group[i] = group_num
                    if i in id_to_lineage:
                        group_lineage[group_num][id_to_lineage[i]] = group_lineage[group_num].get(id_to_lineage[i],0) + 1
    return seqs_to_group, group_lineage
# %%
# 获取有多少类
all_time = ['2020-01', '2020-02', '2020-03', '2020-04', '2020-05', '2020-06', '2020-07', '2020-08', '2020-09', '2020-10', '2020-11', '2020-12', 
            '2021-01', '2021-02', '2021-03', '2021-04', '2021-05', '2021-06', '2021-07', '2021-08', '2021-09', '2021-10', '2021-11', '2021-12', 
            '2022-01', '2022-02', '2022-03', '2022-04', '2022-05', '2022-06', '2022-07', '2022-08', '2022-09', '2022-10', '2022-11', '2022-12', 
            '2023-01', '2023-02', '2023-03', '2023-04', '2023-05', '2023-06', '2023-07', '2023-08', '2023-09', '2023-10', '2023-11', '2023-12', 
            '2024-01', '2024-02', '2024-03', '2024-04', '2024-05', '2024-06', '2024-07', '2024-08', '2024-09', '2024-10', '2024-11', '2024-12', ]
# %%

# %%
def get_antigenic_relationship(file):
    antigenic_data = pd.read_csv(file)
    antigenic_relationship = {}
    strain_a = list(antigenic_data['strain_a'])
    strain_b = list(antigenic_data['strain_b'])
    result = list(antigenic_data['result'])
    
    for i in tqdm(range(len(strain_a))):
        key = '-'.join(sorted([strain_a[i], strain_b[i]]))
        # 1是相似的
        antigenic_relationship[key] = 1 if result[i] > 0 else 0
    return antigenic_relationship
# %%
def get_donminant_similar_rate(seq_base1,seq_base2,antigenic_relationship,alternate_dict):
    similar_pair_num = pair_number = 0
    for seq1 in seq_base1:
        for seq2 in seq_base2:
            if seq1 != seq2:
                pair_number += 1
                if alternate_dict[seq1] !=  alternate_dict[seq2]:
                    key = '-'.join(sorted([alternate_dict[seq1], alternate_dict[seq2]]))
                    similar_pair_num += antigenic_relationship[key]
                else:
                    # 已经测试过全0的是相似的了，受体结合距离变大更加相似
                    similar_pair_num += 1
    return similar_pair_num / pair_number
# %%

# %%
data = pd.read_csv('../2/sample_time//new_meta_data.csv')
seq_date = dict(zip(data['Accession ID'],data['Collection date']))
seq_to_alternative =dict(zip(data['Accession ID'],data['alternative_seq']))
seq_to_group = dict(zip(data['alternative_seq'],data['group']))
clade =  dict(zip(data['Accession ID'],data['Clade']))
ba5 = []
for seq in seq_date:
    if seq_date[seq] < '2021':
        if seq_to_group[seq_to_alternative[seq]] == 4:
            ba5.append(seq)
ba5

ba2 = []
for seq in seq_date:
    if seq_date[seq] < '2021':
        if seq_to_group[seq_to_alternative[seq]] == 6:
            ba2.append(seq)
ba2

ba1 = []
for seq in seq_date:
    if seq_date[seq] < '2021-07':
        if seq_to_group[seq_to_alternative[seq]] == 7:
            ba1.append(seq)
ba1

delta = []
for seq in seq_date:
    if seq_date[seq] < '2021':
        if seq_to_group[seq_to_alternative[seq]] == 5:
            if clade[seq] == 'GK':
                delta.append(seq)
delta

abnormal = delta + ba1 + ba5 + ba2
drop_data = data[data['Accession ID'].isin(abnormal)]
# %%
# 获取毒株的谱系信息，时间信息（确定最后一个月的流行情况），
data = data[~data['Accession ID'].isin(abnormal)]
data = data[data['Collection date'] != '2021']
ids = list(data['Accession ID'])
lineages = list(data['Lineage'])
region = list(data['Location'])
seq_to_group = dict(zip(data['Accession ID'],data['group']))

data['date'] = [format_date(i) for i in data['Collection date']]
date = [format_date(i) for i in data['Collection date']]
alternate_dict = dict(zip(data['Accession ID'],data['alternative_seq']))
id_to_lineage = {}
for i in tqdm(range(len(ids))):
    if pd.notna(ids[i]) and ids[i].startswith('EP'):
        id_to_lineage[ids[i]] = lineages[i]

from collections import defaultdict
date_group_seqs = defaultdict(list)
for i in range(len(ids)):
    date_group_seqs[date[i]].append(ids[i])
date_group_seqs = dict(date_group_seqs)

# %%
antigenic_relationship = get_antigenic_relationship('../2/sample_time/tem_result/predict_result.csv')
# %%
mcl_result = {'2020-01': 100, '2020-02': 100, '2020-03': 100, '2020-04': 100, '2020-05': 100, '2020-06': 100, '2020-07': 100, '2020-08': 100, '2020-09': 100, '2020-10': 100, '2020-11': 100, '2020-12': 100, '2021-01': 100, '2021-02': 100, '2021-03': 100, '2021-04': 100, '2021-05': 100, '2021-06': 100, '2021-07': 100, '2021-08': 100, '2021-09': 100, '2021-10': 100, '2021-11': 100, '2021-12': 100, '2022-01': 100, '2022-02': 100, '2022-03': 100, '2022-04': 100, '2022-05': 100, '2022-06': 100, '2022-07': 100, '2022-08': 100, '2022-09': 100, '2022-10': 100, '2022-11': 100, '2022-12': 100, '2023-01': 101, '2023-02': 100, '2023-03': 101, '2023-04': 101, '2023-05': 101, '2023-06': 101, '2023-07': 101, '2023-08': 101, '2023-09': 100, '2023-10': 100, '2023-11': 100, '2023-12': 100, '2024-01': 100, '2024-02': 101, '2024-03': 100, '2024-04': 103, '2024-05': 100, '2024-06': 100, '2024-07': 100, '2024-08': 100, '2024-09': 100, '2024-10': 101, '2024-11': 100, '2024-12': 100}

# 获取类的数量信息
cluster_num = {'2020-01':1}
previous_cluster_num = 1
for i in range(1,
               len(all_time)):
    month = all_time[i]
    # 获取类的数量信息
    cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
    seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,
                                               max(len(set(data[data['date'] <= all_time[i]]['alternative_seq']))/ 100,10))
    cluster_num[month] = max(seqs_to_group.values())

# %%
new_cluster = {}
dominant_similar = {}
cluster_similar = {}
previous_similar = {}
dominant_clusters = {}
seq_base = []
i = 0
month = all_time[i]
seq_base = date_group_seqs['2019-12'].copy()
previous_seqs = date_group_seqs['2019-12'].copy()
present_seqs = date_group_seqs[all_time[i]].copy()
seq_base.extend(present_seqs)
dominant_similar[month] = get_donminant_similar_rate(present_seqs,present_seqs,antigenic_relationship,alternate_dict)
previous_similar[month] = get_donminant_similar_rate(previous_seqs,present_seqs,
                                                                    antigenic_relationship,alternate_dict)

# 获取presentseq的类信息，以判断保护效果
cluster_file_present = f'./tem_result/mcl/{all_time[i]}/{all_time[i]}_out.I{mcl_result[all_time[i]]}'
seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,
                                                           id_to_lineage,8)
new_clusters = [seqs_to_group_present[seq] for seq in present_seqs if seq in seqs_to_group_present] 
dominant_cluster = statistics.mode(new_clusters)
cluster_seqs = [seq for seq in seq_base if seqs_to_group_present.get(seq,'') == dominant_cluster]
cluster_similar[month] = get_donminant_similar_rate(cluster_seqs,cluster_seqs,
                                                 antigenic_relationship,alternate_dict)
new_cluster[month] = 0
# %%
for i in tqdm(range(1,len(all_time))):
    month = all_time[i]
    new_cluster[month] = 0
    if cluster_num[month] != cluster_num[all_time[i-1]]:
        new_cluster[month] = 1    
    previous_seqs = date_group_seqs[all_time[i-1]]
    present_seqs = date_group_seqs[all_time[i]] 
    seq_base.extend(present_seqs)
    dominant_similar[month] = get_donminant_similar_rate(present_seqs,present_seqs,antigenic_relationship,alternate_dict)
    previous_similar[month] = get_donminant_similar_rate(previous_seqs,present_seqs,
                                                                        antigenic_relationship,alternate_dict)
    
    cluster_file_present = f'./tem_result/mcl/{all_time[i]}/{all_time[i]}_out.I{mcl_result[all_time[i]]}'
    seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,
                                                               id_to_lineage,
                                                               max(len(set(data[data['date'] <= all_time[i]]['alternative_seq']))/ 100,10))
    new_clusters = [seqs_to_group_present[seq] for seq in present_seqs if seq in seqs_to_group_present] 
    dominant_cluster = statistics.mode(new_clusters)
    print(len(present_seqs))
    cluster_seqs = [seq for seq in seq_base if seqs_to_group_present.get(seq,'') == dominant_cluster]
    cluster_similar[month] = get_donminant_similar_rate(cluster_seqs,cluster_seqs,
                                                     antigenic_relationship,alternate_dict)
# %%
len(seqs_to_group),len(date_group_seqs[all_time[i]])
# %%
cluster_name = {
    1:'AC-Ⅵ',
    2:'AC-Ⅶ',
    3:'AC-Ⅰ',
    4:'AC-Ⅴ',
    5:'AC-Ⅱ',
    6:'AC-Ⅳ',
    7:'AC-Ⅲ',
}

dominant_cluster = {}
for i in range(0,len(all_time)):
    clusters_seqs = date_group_seqs[all_time[i]].copy()
    clusters = [seq_to_group[i] for i in clusters_seqs]
    dominant_cluster[all_time[i]] = cluster_name[statistics.mode(clusters)]
# %%
c = {
    'Time':all_time, # 推荐的时间点
    'Cluster num':[cluster_num[i] for i in all_time], # 和上一个时间点的相似率
    'dominant_clusters':[dominant_cluster[i] for i in all_time], # 上一个时间点的流行类内部的相似率
    'new_cluster':[new_cluster[i] for i in all_time], # 上一个时间点的流行类内部的相似率
    'cluster_similar':[round(cluster_similar[i],3) for i in all_time], # 疫苗株
    'dominant_similar':[round(dominant_similar[i],3) for i in all_time], # 谱系
    'previous_similar':[round(previous_similar[i],3) for i in all_time], # 康源簇
    
}
result = pd.DataFrame(c)
result.to_csv('./month_result.csv',index = False)
# %%
result
# %%
i = 37
clusters_seqs = date_group_seqs[all_time[i]].copy()
clusters = [seq_to_group[i] for i in clusters_seqs]
dominant_cluster[all_time[i]] = cluster_name[statistics.mode(clusters)]
all_time[i],statistics.mode(clusters),len(clusters)
# %%
i = 36
month = all_time[i]
new_cluster[month] = 0
if cluster_num[month] != cluster_num[all_time[i-1]]:
    new_cluster[month] = 1    
previous_seqs = date_group_seqs[all_time[i-1]]
present_seqs = date_group_seqs[all_time[i]] 


cluster_file_present = f'./tem_result/mcl/{all_time[i]}/{all_time[i]}_out.I{mcl_result[all_time[i]]}'
seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,
                                                           id_to_lineage,8)
new_clusters = [seqs_to_group_present[seq] for seq in present_seqs if seq in seqs_to_group_present] 
dominant_cluster = statistics.mode(new_clusters)

cluster_seqs = [seq for seq in seq_base if seqs_to_group_present.get(seq,'') == dominant_cluster]
cluster_similar[month] = get_donminant_similar_rate(cluster_seqs,cluster_seqs,
                                                 antigenic_relationship,alternate_dict)
# %%
month,set(seqs_to_group_present.values())
# %%
i = 24
month = all_time[i]
new_cluster[month] = 0
if cluster_num[month] != cluster_num[all_time[i-1]]:
    new_cluster[month] = 1    
previous_seqs = date_group_seqs[all_time[i-1]]
present_seqs = date_group_seqs[all_time[i]] 


cluster_file_present = f'./tem_result/mcl/{all_time[i]}/{all_time[i]}_out.I{mcl_result[all_time[i]]}'
seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,
                                                           id_to_lineage,8)
new_clusters = [seqs_to_group_present[seq] for seq in present_seqs if seq in seqs_to_group_present] 
dominant_cluster = statistics.mode(new_clusters)

cluster_seqs = [seq for seq in seq_base if seqs_to_group_present.get(seq,'') == dominant_cluster]
cluster_similar[month] = get_donminant_similar_rate(cluster_seqs,cluster_seqs,
                                                 antigenic_relationship,alternate_dict)
# %%
month,set(seqs_to_group_present.values())
# %%
