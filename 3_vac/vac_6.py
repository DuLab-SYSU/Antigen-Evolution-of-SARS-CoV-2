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
        if datetime(2020, 1, 1) <= parsed_date <= datetime(2024, 12, 31):
            formatted_date = parsed_date.strftime('%Y-%m')
            return formatted_date
        else:
            return ''
    except ValueError:
        return ''
# %%
def get_cluster(file_name,id_to_lineage,threshold):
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
all_time = ['2020-01', '2020-02', '2020-03', '2020-04', '2020-05', '2020-06', '2020-07', '2020-08', '2020-09', '2020-10', '2020-11', '2020-12', 
            '2021-01', '2021-02', '2021-03', '2021-04', '2021-05', '2021-06', '2021-07', '2021-08', '2021-09', '2021-10', '2021-11', '2021-12', 
            '2022-01', '2022-02', '2022-03', '2022-04', '2022-05', '2022-06', '2022-07', '2022-08', '2022-09', '2022-10', '2022-11', '2022-12', 
            '2023-01', '2023-02', '2023-03', '2023-04', '2023-05', '2023-06', '2023-07', '2023-08', '2023-09', '2023-10', '2023-11', '2023-12', 
            '2024-01', '2024-02', '2024-03', '2024-04', '2024-05', '2024-06', '2024-07', '2024-08', '2024-09', '2024-10', '2024-11', '2024-12', ]
# %%

# %%
def get_antigenic_relationship(file):
    'return pair: similarity'
    antigenic_data = pd.read_csv(file)
    antigenic_relationship = {}
    strain_a = list(antigenic_data['strain_a'])
    strain_b = list(antigenic_data['strain_b'])
    result = list(antigenic_data['result'])
    
    for i in tqdm(range(len(strain_a))):
        key = '-'.join(sorted([strain_a[i], strain_b[i]]))
        antigenic_relationship[key] = 1 if result[i] > 0 else 0
    return antigenic_relationship
# %%
def get_donminant_similar_rate(seq_base1,seq_base2,antigenic_relationship):
    similar_pair_num = pair_number = 0
    for seq1 in seq_base1:
        for seq2 in seq_base2:
            if seq1 != seq2:
                pair_number += 1
                key = '-'.join(sorted([seq1, seq2]))
                similar_pair_num += antigenic_relationship[key]
    return similar_pair_num / pair_number
# %%
def get_seqs_degree(aim_seqs,scope_seqs,antigenic_relationship):
    '''
    return the last highest degree seq and its degree
    '''
    seqs_degree = {}
    max_degree = 0
    candidate = ''
    for seq1 in aim_seqs:
        similar_seqs_num = 0
        for seq2 in scope_seqs:
            if seq1 != seq2:
                key = '-'.join(sorted([seq1, seq2]))
                similar_seqs_num += antigenic_relationship[key]
        seqs_degree[seq1] = similar_seqs_num
        if similar_seqs_num >= max_degree:
            candidate = seq1
            max_degree = similar_seqs_num
    return candidate, max_degree
# %%
def get_candidate_effort(candidate_seq,scope_seqs,antigenic_relationship):
    similar_seqs_num = 0
    for seq in scope_seqs:
        if seq != candidate_seq:
            key = '-'.join(sorted([candidate_seq, seq]))
            similar_seqs_num += antigenic_relationship[key]
        else:
            similar_seqs_num += 1
    return similar_seqs_num / len(scope_seqs)
# %%

# %%
with open('../2/sample_time//tem_result/sample_origin_mafft_normal_maffted.fasta')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            seqs[tem_name] = tem_seq
            tem_name = line.split('|')[-2]
            tem_seq = ''
        else:
            tem_seq += line
seqs[tem_name] = tem_seq
seqs.pop('')
len(seqs)
# %%

# %%
data = pd.read_csv('../2/sample_time//new_meta_data.csv')
abnormal = ['EPI_ISL_19214820', 'EPI_ISL_19214819', 'EPI_ISL_19214826', 'EPI_ISL_19268887', 'EPI_ISL_6463332', 'EPI_ISL_4768101', 'EPI_ISL_6463485', 'EPI_ISL_11825778', 'EPI_ISL_14218677', 'EPI_ISL_14218658', 'EPI_ISL_14471084', 'EPI_ISL_13077035', 'EPI_ISL_14218656', 'EPI_ISL_13316741', 'EPI_ISL_14218678']
data = data[~data['Accession ID'].isin(abnormal)]

# %%
data.dropna(subset=['group']).shape
# %%
ids = list(data['alternative_seq'])
lineages = list(data['Lineage'])
region = list(data['Location'])
date = [format_date(i) for i in data['Collection date']]
id_to_lineage = {}
for i in tqdm(range(len(ids))):
    if pd.notna(ids[i]) and ids[i].startswith('EP'):
        id_to_lineage[ids[i]] = lineages[i]

from collections import defaultdict
date_group_seqs = defaultdict(list)
for i in range(len(ids)):
    if ids[i] in seqs:
        date_group_seqs[date[i]].append(ids[i])
date_group_seqs = dict(date_group_seqs)
# %%
antigenic_relationship = get_antigenic_relationship('../2/sample_time/tem_result/predict_result.csv')
# %%
mcl_result = {'2020-01': 100, '2020-04': 100, '2020-07': 100, '2020-10': 100, '2021-01': 100, '2021-04': 100, '2021-07': 100, '2021-10': 100, '2022-01': 100, '2022-04': 100, '2022-07': 100, '2022-10': 100, '2023-01': 100, '2023-04': 100, '2023-07': 100, '2023-10': 100, '2024-01': 100, '2024-04': 100, '2024-07': 100, '2024-10': 100}

cluster_num = {}
previous_cluster_num = 1
for i in range(0,len(all_time),3):
    month = all_time[i]
    cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
    seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i+2]]['alternative_seq'])) / 100,10))
    cluster_num[month] = max(seqs_to_group.values())

# %%
cluster_statue = {'2020-07': 'constant'}
# %%
for i in range(12,len(all_time),6):
    if cluster_num[all_time[i-3]] == cluster_num[all_time[i-9]]:
        cluster_statue[all_time[i]] = 'constant'
    else:
        cluster_statue[all_time[i]] = 'change'
print(cluster_statue,cluster_num)
# %%
for i in range(12,len(all_time),6):
    month = all_time[i]
    if cluster_statue[month] == 'constant':
        print(f'===================cases{month,cluster_statue[month],cluster_num[month]}--------------------------')
        month = all_time[i-3]
        print(month)
        cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
        seqs_to_group, group_lineage = get_cluster(cluster_file,
                                                   id_to_lineage,
                                                   max(len(set(data[data['Collection date'] <= all_time[i-1]]['alternative_seq'])) / 100,
                                                       10))
        for cluster in group_lineage:
            print(cluster,sum(group_lineage[cluster].values()))
            for key,value in group_lineage[cluster].items():
                if value > 20:
                    print(key,value)
        print('----------------')
        month = all_time[i-9]
        print(month)
        cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
        seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,
                                                   max(len(set(data[data['Collection date'] <= all_time[i-7]]['alternative_seq'])) / 100,10))
        for cluster in group_lineage:
            print(cluster,sum(group_lineage[cluster].values()))
            for key,value in group_lineage[cluster].items():
                if value > 20:
                    print(key,value)
# %%
new_appear_cluster = {}
for i in range(12,len(all_time),6):
    month = all_time[i]
    if cluster_statue[month] == 'change':
        new_appear_cluster[month] = ''
        print(f'===================cases{month,cluster_statue[month],cluster_num[month]}--------------------------')
        print('----------------')
        month = all_time[i-3]
        print(month)
        cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
        seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i-1]]['alternative_seq'])) / 100,10))
        for cluster in group_lineage:
            print(cluster,sum(group_lineage[cluster].values()))
            for key,value in group_lineage[cluster].items():
                if value > 15:
                    print(key,value)
        month = all_time[i-9]
        print(month)
        cluster_file = f'./tem_result/mcl/{month}/{month}_out.I{mcl_result[month]}'
        seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i-7]]['alternative_seq'])) / 100,10))
        for cluster in group_lineage:
            print(cluster,sum(group_lineage[cluster].values()))
            for key,value in group_lineage[cluster].items():
                if value > 15:
                    print(key,value)
# %%
new_appear_cluster['2021-07'] = 2
new_appear_cluster['2022-01'] = 3
new_appear_cluster['2022-07'] = 5
new_appear_cluster['2023-07'] = 3
new_appear_cluster['2024-01'] = 7
# %%
dominant_similar_rate = {}
inner_similar_rate = {}

vaccine_strain_three_month = {}      
vaccine_lineage_three_month = {} 
vaccine_cluster_three_month = {}  
protection_same_three_month = {}
protection_all_three_month = {}
propotion = {}

i = 0
month = all_time[i]

previous_seqs = ['EPI_ISL_402129']
present_seqs = date_group_seqs[all_time[i]] + date_group_seqs[all_time[i+1]] + date_group_seqs[all_time[i+2]] + date_group_seqs[all_time[i+3]] + date_group_seqs[all_time[i+4]] + date_group_seqs[all_time[i+5]]
dominant_similar_rate[month] = ''
inner_similar_rate[month] = ''
cluster_file_present = f'./tem_result/mcl/{all_time[i+3]}/{all_time[i+3]}_out.I{mcl_result[all_time[i+3]]}'
seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i+5]]['alternative_seq'])) / 100,10))
dominant_cluster = 1
propotion[month] = ''
candidate = 'EPI_ISL_402129'
vaccine_strain_three_month[month] = candidate 
vaccine_lineage_three_month[candidate] = ''
vaccine_cluster_three_month[candidate] = ''

protection_all_three_month[candidate] = get_candidate_effort(candidate,present_seqs,antigenic_relationship)
popular_same_cluster_seqs = [seq for seq in present_seqs if seqs_to_group_present.get(seq,'') == seqs_to_group_present[candidate]]
protection_same_three_month[candidate] = get_candidate_effort(candidate,popular_same_cluster_seqs,antigenic_relationship)
# %%
for i in range(6,len(all_time),6):
    month = all_time[i]
    
    cluster_file = f'./tem_result/mcl/{all_time[i-3]}/{all_time[i-3]}_out.I{mcl_result[all_time[i-3]]}'
    seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i-1]]['alternative_seq'])) / 100,10))
    print(i,month,cluster_num[all_time[i-3]])
    
    previous_seqs = date_group_seqs[all_time[i-3]] + date_group_seqs[all_time[i-2]] + date_group_seqs[all_time[i-1]] + date_group_seqs[all_time[i-6]] + date_group_seqs[all_time[i-4]] + date_group_seqs[all_time[i-5]]
    present_seqs = date_group_seqs[all_time[i]] + date_group_seqs[all_time[i+1]] + date_group_seqs[all_time[i+2]] + date_group_seqs[all_time[i+3]] + date_group_seqs[all_time[i+4]] + date_group_seqs[all_time[i+5]]
    print(len(previous_seqs),len(present_seqs))
    dominant_similar_rate[month] = get_donminant_similar_rate(previous_seqs,previous_seqs,antigenic_relationship)
    new_clusters = [seqs_to_group[seq] for seq in previous_seqs if seq in seqs_to_group] 

    new_inner_seqs = [seq for seq in previous_seqs if seqs_to_group.get(seq,'') == statistics.mode(new_clusters)]
    inner_similar_rate[month] = get_donminant_similar_rate(new_inner_seqs,new_inner_seqs,antigenic_relationship)
    
    cluster_file_present = f'./tem_result/mcl/{all_time[i+3]}/{all_time[i+3]}_out.I{mcl_result[all_time[i+3]]}'
    seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,
                                                               id_to_lineage,max(len(set(data[data['Collection date'] <= all_time[i+5]]['alternative_seq'])) / 100,10))
    one_month_cluster = [seqs_to_group[seq] for seq in date_group_seqs[all_time[i-1]] if seq in seqs_to_group] 
    
    if cluster_statue.get(all_time[i],'') == 'constant':
        print('constant')

        dominant_cluster = statistics.mode(new_clusters)
        print(dominant_cluster)
        propotion[month] = ''
        candidate_seqs = [seq for seq in previous_seqs if seqs_to_group.get(seq,'') == dominant_cluster]
    elif cluster_statue.get(all_time[i],'') == 'change':
        print('change',new_appear_cluster[month])
        print(statistics.mode(new_clusters))
        print(one_month_cluster.count(new_appear_cluster[month]) / len(one_month_cluster))
        propotion[month] = one_month_cluster.count(new_appear_cluster[month]) / len(one_month_cluster)
        if propotion[month] > 0.15:
            candidate_seqs = [seq for seq in previous_seqs if seqs_to_group.get(seq,'') == new_appear_cluster[month]]
    else:
        print('error',month)
        
    candidate, max_degree = get_seqs_degree(candidate_seqs,candidate_seqs,antigenic_relationship)
    vaccine_strain_three_month[month] = candidate 
    
    vaccine_lineage_three_month[candidate] = id_to_lineage[candidate] 
    vaccine_cluster_three_month[candidate] = seqs_to_group[candidate]
    
    ## 疫苗效果
    protection_all_three_month[candidate] = get_candidate_effort(candidate,present_seqs,antigenic_relationship)
    popular_same_cluster_seqs = [seq for seq in present_seqs if seqs_to_group_present.get(seq,'') == seqs_to_group_present[candidate]]
    protection_same_three_month[candidate] = get_candidate_effort(candidate,popular_same_cluster_seqs,antigenic_relationship)

    print()
# %%
month = '2025-01'
i = len(all_time)
cluster_file = f'./tem_result/mcl/{all_time[i-3]}/{all_time[i-3]}_out.I{mcl_result[all_time[i-3]]}'
seqs_to_group, group_lineage = get_cluster(cluster_file,id_to_lineage,100)
print(i,month,cluster_num[all_time[i-3]])

previous_seqs = date_group_seqs[all_time[i-3]] + date_group_seqs[all_time[i-2]] + date_group_seqs[all_time[i-1]] + date_group_seqs[all_time[i-6]] + date_group_seqs[all_time[i-4]] + date_group_seqs[all_time[i-5]]
new_clusters = [seqs_to_group[seq] for seq in previous_seqs if seq in seqs_to_group] 
new_inner_seqs = [seq for seq in previous_seqs if seqs_to_group.get(seq,'') == statistics.mode(new_clusters)]
dominant_cluster = statistics.mode(new_clusters)

dominant_similar_rate[month] = get_donminant_similar_rate(previous_seqs,previous_seqs,antigenic_relationship)
inner_similar_rate[month] = get_donminant_similar_rate(new_inner_seqs,new_inner_seqs,antigenic_relationship)

print(len(new_clusters),len(seqs_to_group),dominant_cluster)
propotion[month] = ''
candidate_seqs = [seq for seq in previous_seqs if seqs_to_group.get(seq,'') == dominant_cluster]
candidate, max_degree = get_seqs_degree(candidate_seqs,candidate_seqs,antigenic_relationship)
vaccine_strain_three_month[month] = candidate 

vaccine_lineage_three_month[candidate] = id_to_lineage[candidate] 
vaccine_cluster_three_month[candidate] = seqs_to_group[candidate]

protection_all_three_month[candidate] = ''
protection_same_three_month[candidate] = ''

# %%
cluster_file_present = f"./tem_result/mcl/2024-10//2024-10_out.I{mcl_result['2024-10']}"
seqs_to_group_present, group_lineage_present = get_cluster(cluster_file_present,id_to_lineage,100)
# %%

# %%
times = list(vaccine_strain_three_month.keys())
vaccines = [vaccine_strain_three_month[i] for i in times]
c = {
    'Recommend Time Point':times,
    'dominant_similar_rate':[dominant_similar_rate[i] for i in times],
    'inner_similar_rate':[inner_similar_rate[i] for i in times],
    'vaccine_strain_three_month':[vaccine_strain_three_month[i] for i in times], # 
    'vaccine_lineage_three_month':[vaccine_lineage_three_month[i] for i in vaccines],
    'vaccine_cluster':[seqs_to_group_present[i] for i in vaccines],
    'protection_same_three_month':[protection_same_three_month[i] for i in vaccines],
    'protection_all_three_month':[protection_all_three_month[i] for i in vaccines],
    'propotion':[propotion[i] for i in times],
}
result_three_month = pd.DataFrame(c)
result_three_month.to_csv('./six_month_result.csv',index = False)

# %%
three_strains = []
three_protect = []
three_time = []
three_cluster = []

for i in range(0,len(all_time),3):
    three_time.append(all_time[i])
    if ('01' in all_time[i]) or ('07' in all_time[i]):
        vac = vaccine_strain_three_month[all_time[i]]
    else:
        vac = vaccine_strain_three_month[all_time[i - 3]]
    three_strains.append(vac)
    three_cluster.append(seqs_to_group[vac])
    present_seqs = date_group_seqs[all_time[i]] + date_group_seqs[all_time[i+1]] + date_group_seqs[all_time[i+2]]
    three_protect.append(get_candidate_effort(vac,present_seqs,antigenic_relationship))

vac = vaccine_strain_three_month['2025-01']
three_time.append('2025-01')

three_strains.append(vac)
three_cluster.append(seqs_to_group[vac])
three_protect.append('')
# %%
c = {
    'three_time':three_time,
    'three_strains':three_strains,
    'three_protect':three_protect,
    'three_cluster':three_cluster
}
result = pd.DataFrame(c)
result.to_csv('six_month_result_for_plot.csv',index=False)