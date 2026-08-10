# %%
import pandas as pd
# %%
data = pd.read_csv('meta_data.csv')
data
# %%
seqs_to_group = {}
group_num = 1
with open('./tem_result/mcl_result//out.I100') as file:
    for line in file:
        strains = line.strip('\n').split('\t')
        if len(strains) > 100:
            for i in strains:
                seqs_to_group[i] = group_num
            group_num += 1
            print(group_num-1,len(strains))
# %%
seqs = {}
with open('./tem_result/sample_origin_mafft_normal_maffted.fasta',encoding='utf-8', errors='replace')as file:
    seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            seqs[tem_name] = tem_seq.replace('-','').replace('\n','').replace('*','')
            tem_name = line.split('|')[2]
            tem_seq = ''
        else:
            tem_seq += line
seqs[tem_name] = tem_seq
seqs.pop('')
# %%
seq_to_name = {}
a = 0
for i in seqs:
    if i in seqs_to_group:
        seq_to_name[seqs[i]] = i
 
# %%
all_seqs = {}
with open('./tem_result/sample.fasta',encoding='utf-8', errors='replace')as file:
    all_seqs = {}
    tem_seq = tem_name = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            all_seqs[tem_name] = tem_seq.replace('-','').replace('\n','').replace('*','')
            tem_name = line.split('|')[2]
            tem_seq = ''
        else:
            tem_seq += line
all_seqs[tem_name] = tem_seq
all_seqs.pop('')

# %%
seq_to_name = dict(seq_to_name)
# %%
data.shape
# %%
all_seq_to_group = {}
for i in all_seqs:
    if all_seqs[i] in seq_to_name:
        all_seq_to_group[i] = seqs_to_group[seq_to_name[all_seqs[i]]]

# %%
data['group'] = [all_seq_to_group.get(i,'') for i in data['Accession ID']]
data = data[data['group'] != '']
data['alternative_seq'] = [seq_to_name[all_seqs[i]] for i in data['Accession ID']]
# %%
data.to_csv('./new_meta_data.csv',index = False)
