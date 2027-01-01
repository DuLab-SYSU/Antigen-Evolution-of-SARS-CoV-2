import pandas as pd

count = 0
with open('../2_cluster_no_hy_even/sample_time/tem_result/sample_origin_mafft_normal_maffted.fasta') as file:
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
len(seqs['>hCoV-19/Wuhan/WIV06/2019|2019-12-30|EPI_ISL_402129|China'])

ref_seq = seqs['>hCoV-19/Wuhan/WIV06/2019|2019-12-30|EPI_ISL_402129|China']

data = pd.read_csv('data_matched.csv')

seqs = list(data['seta_seq']) + list(data['test_seq'])

seqs = list(set(seqs))

seqs = [i.replace('*', '') for i in seqs]

a = 0
with open('seq_in_num.fasta', 'w') as file:
    for seq in seqs:
        file.write('>' + str(a) + '\n')
        file.write(seq + '\n')
        a += 1

    file.write('>ref\n' + ref_seq.replace('-', ''))

import os

os.system('"/usr/bin/mafft" --thread 30 --auto --inputorder "./seq_in_num.fasta" > "seq_in_num_maffted.fasta"')

count = 0
with open('./seq_in_num_maffted.fasta') as file:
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

len(seqs['>ref'])

seq_dict = {}
for seq in seqs.values():
    seq_dict[seq.replace('-', '')] = seq

data['seta_seq'] = data['seta_seq'].str.replace('*', '')
data['test_seq'] = data['test_seq'].str.replace('*', '')
data['sera_seq_align'] = data['seta_seq'].map(seq_dict)
data['test_seq_align'] = data['test_seq'].map(seq_dict)

set(data['sera_seq_align'])

data.to_csv('data_align.csv', index=False)
