# %%
from tqdm import tqdm
from datetime import datetime
import numpy as np
import pandas as pd

# %%
seqs_to_group = {}
cluster_proportion = {}
group_num = 1
with open('./tem_result/mcl_result//out.I100') as file:
    for line in file:
        strains = line.strip('\n').split('\t')
        if len(strains) > 100:
            cluster_proportion[group_num] = []
            for i in strains:
                seqs_to_group[i] = group_num
            group_num += 1
            print(group_num-1,len(strains))
# %%
seqs_to_group['EPI_ISL_402129']
# %%
data = pd.read_csv('./new_meta_data.csv')
regions = [i.split('/')[0].strip() for i in list(data['Location'])]
data['region'] = regions
set(regions)
data = data[data['Collection date'].str.count('-')>1]
data['date'] = [datetime.strptime(i,'%Y-%m-%d').strftime('%Y-%m') for i in data['Collection date']]
data
# %%
from collections import defaultdict
group_in_time = defaultdict(list)
groups = list(data['group'])
dates = list(data['date'])
for i in range(len(dates)):
    group_in_time[dates[i]].append(groups[i])
# %%
times = sorted(group_in_time.keys())
# %%
times.remove('2019-12')
cluster_one_month = {}
for i in range(len(times)):
    cluster_one_month[times[i]] = group_in_time[times[i]]

# %%
proportions = []
cluster_proportion_one = {}
for i in range(1,group_num):
    cluster_proportion_one[i] = []

order_number = [3,5,7,6,4,1,2]

for time in cluster_one_month.keys():
    for i in order_number:
        cluster_proportion_one[i].append(cluster_one_month[time].count(i) / len(cluster_one_month[time]))
# %%
types_one = list(cluster_proportion_one.keys())
proportions_one = list(cluster_proportion_one.values())
# %%
proportions_for_plot_one = []
for i in order_number:
    proportions_for_plot_one.append(cluster_proportion_one[i])
    
matrix_one = np.array(proportions_for_plot_one)

# %%
cluster_name = []
emergent = []
peak = []
dominant = []
decay = []
all_time = ['2020-01', '2020-02', '2020-03', '2020-04', '2020-05', '2020-06', '2020-07', '2020-08',
            '2020-09', '2020-10', '2020-11', '2020-12', '2021-01', '2021-02', '2021-03', '2021-04', 
            '2021-05', '2021-06', '2021-07', '2021-08', '2021-09', '2021-10', '2021-11', '2021-12', 
            '2022-01', '2022-02', '2022-03', '2022-04', '2022-05', '2022-06', '2022-07', '2022-08', 
            '2022-09', '2022-10', '2022-11', '2022-12', '2023-01', '2023-02', '2023-03', '2023-04', 
            '2023-05', '2023-06', '2023-07', '2023-08', '2023-09', '2023-10', '2023-11', '2023-12', 
            '2024-01', '2024-02', '2024-03','2024-04', 
            '2024-05', '2024-06', '2024-07', '2024-08', '2024-09', '2024-10', '2024-11', '2024-12',]

results = []
for row in matrix_one:
    first_gt_15_idx = np.argmax(row > 0.15)
    first_gt_50_idx = np.argmax(row > 0.50)
    max_idx = np.argmax(row)
    
    post_max_below_50_idx = np.argmax(row[max_idx:] < 0.50) + max_idx if np.any(row[max_idx:] < 0.50) else None
    
    post_max_below_15_idx = np.argmax(row[max_idx:] < 0.15) + max_idx if np.any(row[max_idx:] < 0.15) else None

    if post_max_below_50_idx is None or post_max_below_50_idx >= len(all_time):
        post_max_below_50_idx = -1
    
    if post_max_below_15_idx is None or post_max_below_15_idx >= len(all_time):
        post_max_below_15_idx = -1
    
    epidemic_start_time = all_time[first_gt_15_idx] if first_gt_15_idx < len(all_time) else None
    dominant_time = all_time[first_gt_50_idx] if first_gt_50_idx < len(all_time) else None
    peak_time = all_time[max_idx] if max_idx < len(all_time) else None
    decline_below_50_time = all_time[post_max_below_50_idx] if post_max_below_50_idx is not None else None
    decline_below_15_time = all_time[post_max_below_15_idx] if post_max_below_15_idx is not None else None
    last = post_max_below_50_idx - first_gt_50_idx
    results.append([
        epidemic_start_time,
        dominant_time,
        peak_time,
        decline_below_50_time,
        decline_below_15_time,
        last
    ])

df_results = pd.DataFrame(results, columns=[
    'Epidemic Start Time',
    'Dominant Time',
    'Peak Time',
    'Decline Below 50% Time',
    'Decline Below 15% Time',
    'Duration(month)'
])

df_results.to_excel('virus_spread_analysis_with_times.xlsx', index=False)