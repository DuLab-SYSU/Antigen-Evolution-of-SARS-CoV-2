# %%
from tqdm import tqdm
from datetime import datetime
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
# %%
count = 0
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
data = pd.read_csv('../2/sample_time//meta_data.csv')
data.shape
# %%
ids = list(data['Accession ID'])
date = [format_date(i) for i in data['Collection date']]

# %%
a = 0
from collections import defaultdict
id_in_time = defaultdict(list)
for i in range(len(ids)):
    if ids[i] in seqs:
        id_in_time[date[i]].append(ids[i])
        a+= 1
# 
id_in_time.pop('2019-12')

# %%
times = sorted(id_in_time.keys())
seqs_three_month = {}
for i in range(0,len(times),3):
    if i + 2 <len(times):
        seqs_three_month[times[i]] = id_in_time[times[i]] + id_in_time[times[i+1]] + id_in_time[times[i+2]]
    else:
        seqs_three_month[times[i]] = id_in_time[times[i]]

# %%
seq_base = ['EPI_ISL_402129']
for i in times[::3]:
    seq_base.extend(seqs_three_month[i])
    with open(f'./tem_result/seqs/{i}.fasta','w')as file:
        print(i,len(seq_base))
        for j in seq_base:
            file.write('>'+j+'\n')
            file.write(seqs[j] + '\n')