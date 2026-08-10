# %%
import pandas as pd
import pycountry
from datetime import datetime
from tqdm import tqdm
import random
import os

with open('../source_data/spikeprot0305/spikeprot0305.fasta',encoding='utf-8', errors='replace')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            if (tem_seq.count('X') == 0 ) and (len(tem_seq)>1220) and (len(tem_seq) <1320):
                seqs[tem_name] = tem_seq
            line = line.strip().split('|')
            tem_name = '>' + '|'.join([line[1],line[2],line[3],line[-1]])
            tem_seq = ''
        else:
            tem_seq += line
if (tem_seq.count('X') == 0 ) and (len(tem_seq)>1220) and (len(tem_seq) <1320):
    seqs[tem_name] = tem_seq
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
seqs_keys = list(seqs.keys())
seqs_in_group = {}
information = []
for i in tqdm(seqs_keys):
    place = pycountry.countries.get(name=i.split('|')[-1])
    time = format_date(i.split('|')[1])
    if time and place:
        seq_info = time+'|'+place.name
        if seq_info not in seqs_in_group:
            seqs_in_group[seq_info] = [{i:seqs[i]}]
        else:
            seqs_in_group[seq_info].append({i:seqs[i]})
# %%
for i in seqs_in_group.keys():
    if '2020-08' in i:
        print(i)
# %%
result_seqs = {}
random.seed(12)
for i in seqs_in_group:
    if i[:7] > '2022':
        if len(seqs_in_group[i]) < 4:
            for j in seqs_in_group[i]:   
                result_seqs.update(j)
        else:
            temp_seqs = random.sample(seqs_in_group[i],4)
            for j in temp_seqs:   
                result_seqs.update(j)
    else :
        if len(seqs_in_group[i]) < 2:
            for j in seqs_in_group[i]:   
                result_seqs.update(j)
        else:
            temp_seqs = random.sample(seqs_in_group[i],2)
            for j in temp_seqs:   
                result_seqs.update(j)
# %%
acc = []
with open('./tem_result/sample.fasta','w')as file:
    for seq in result_seqs:
        file.write(seq+'\n')
        file.write(result_seqs[seq]+'\n')
        acc.append(seq.split('|')[-2])

# %%
seq_to_name = {}
for i in result_seqs:
    if result_seqs[i] not in seq_to_name:
        seq_to_name[result_seqs[i]] = i
print(len(result_seqs), len(seq_to_name))
# %%
ref_name  = '>hCoV-19/Wuhan/WIV06/2019|2019-12-30|EPI_ISL_402129|China'
ref = seqs[ref_name]
ref_name in seq_to_name.values()
# %%
with open('./tem_result/sample_origin.fasta','w')as file:
    for seq in seq_to_name:
        file.write(seq_to_name[seq]+'\n')
        file.write(seq+'\n')
    if not ref_name in seq_to_name.values():
        file.write(ref_name+'\n')
        file.write(ref+'\n')
# %%
os.system('"/usr/bin/mafft" --thread 30 --auto --inputorder "./tem_result/sample_origin.fasta" > "./tem_result/sample_origin_maffted.fasta"')
# %%
seqs = {}
with open('./tem_result/sample_origin_maffted.fasta',encoding='utf-8', errors='replace')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            seqs[tem_name] = tem_seq
            tem_name = line
            tem_seq = ''
        else:
            tem_seq += line
seqs[tem_name] = tem_seq
seqs.pop('')
# %%
ref_name  = '>hCoV-19/Wuhan/WIV06/2019|2019-12-30|EPI_ISL_402129|China'
ref = seqs[ref_name]
# %%
seqs_list = list(seqs.values())
abnormal_sites = []
for i in range(len(ref)):
    if ref[i] == '-':
        count = 0
        for j in range(len(seqs_list)):
            if seqs_list[j][i] == '-':
                count += 1
        if count > len(seqs_list) * 0.99:
            abnormal_sites.append(i)

# %%
seqs_list = list(seqs.values())
abnormal_seqs = []
for seq in seqs_list:
    for site in abnormal_sites:
        if seq[site] != '-': 
            abnormal_seqs.append(seq)
            continue
print(len(abnormal_sites),len(abnormal_seqs),len(ref))
# %%
count = 0
with open('./tem_result/sample_origin_mafft_normal.fasta','w')as file:
    for i in seqs:
        if seqs[i] not in abnormal_seqs:
            file.write(i+'\n')
            file.write(seqs[i].replace('-','')+'\n')

# %%
os.system('"/usr/bin/mafft" --thread 25 --auto --inputorder "./tem_result/sample_origin_mafft_normal.fasta" > "./tem_result/sample_origin_mafft_normal_maffted.fasta"')
# %%
count = 0
with open('./tem_result/sample_origin_mafft_normal_maffted.fasta')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            seqs[tem_name] = tem_seq
            tem_name = line
            tem_seq =''
        else:
            tem_seq += line
seqs[tem_name] = tem_seq
seqs.pop('')
