# %%
groups = {}
group_seqs = {}
a = 1
with open('../sample_time/tem_result/mcl_result/out.I100') as file:
    for line in file:
        strains = line.strip('\n').split('\t')
        if len(strains) > 100:
            group_seqs[a] = strains
            print('------')
            for i in strains:
                groups[i] = a
            a += 1
# %%
seqs = {}
names = []
flag = 0
with open('../sample_time//tem_result//sample_origin_mafft_normal_maffted.fasta')as file:
    tem_name = tem_seq = ''
    for line in file:
        line = line.strip()
        if '>' in line:
            if flag == 1:
                seqs[tem_name] = tem_seq
                flag = 0
            tem_name = line.split('|')[-2]
            names.append(tem_name+'\n')
            if tem_name in groups:
                tem_name = tem_name + '_group_' + str(groups[tem_name])
                flag = 1
            tem_seq = ''
        else:
            tem_seq += line
if flag == 1:
    seqs[tem_name] = tem_seq

# %%
import random
sample_seq = []
random.seed(0)

for key, seq_list in group_seqs.items():
    sample_size = int(len(seq_list) * 0.15)
    tem_result = random.sample(seq_list, sample_size)
    sampled = [i + '_group_' + str(key) for i in tem_result]
    sample_seq.extend(sampled)

# %%
sample_seqs = {}
for i in sample_seq:
    sample_seqs[i] = seqs[i]

# %%
with open('.//seq_sampled_for_tree.fasta','w')as file:
    for seq in sample_seqs:
        tem_name = seq[:seq.index('group')-1]
        if (tem_name in groups) and (groups[tem_name] != 0):
            file.write('>' + seq+'\n')
            file.write(seqs[seq].replace('-','')+'\n')
            
        else:
            print(1)
    if 'EPI_ISL_402129_group_3' not in sample_seqs:
        file.write('>EPI_ISL_402129_group_3\n')
        file.write(seqs['EPI_ISL_402129_group_3'].replace('-','')+'\n')

# %%
import os
# %%
os.system('mafft --thread 10 --auto --inputorder ./seq_sampled_for_tree.fasta > seq_sampled_for_tree_mafft.fasta')
os.system('fasttree  -gamma -boot 1000  seq_sampled_for_tree_mafft.fasta > sample_fasttree.tree')