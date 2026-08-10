# %%
import pandas as pd
import numpy as  np
import seaborn as sns
from tqdm import tqdm
import os
from pandarallel import pandarallel
pandarallel.initialize(nb_workers=25)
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
seqs_name = list(seqs.keys())
len(set(seqs_name)) == len(seqs_name)
# %%
strain_a = []
strain_b = []
for i in range(len(seqs_name)):
    for j in range(i+1,len(seqs_name)):
        strain_a.append(seqs_name[i])
        strain_b.append(seqs_name[j])
c  = {
    'strain_a':strain_a,
    'strain_b':strain_b
}
data = pd.DataFrame(c)
# %%
seq_a = [seqs[i] for i in strain_a]
seq_b = [seqs[i] for i in strain_b]

data['seq_a'] = seq_a
data['seq_b'] = seq_b
# %%
def calculate_property_difference(row, property_dict):

    seq1 = row['seq_a']
    seq2 = row['seq_b']
        
    differences = []
    for aa1, aa2 in zip(seq1, seq2):
        if (aa1 != aa2) :
            if (aa1 in property_dict) and (aa2 in property_dict):
                property_difference = abs(float(property_dict[aa1]) - float(property_dict[aa2]))
                differences.append(property_difference)
            elif (aa1 == '-') and (aa2 in property_dict):
                tem1 = abs(max(property_dict.values()) - property_dict[aa2])
                tem2 = abs(min(property_dict.values()) - property_dict[aa2])
                differences.append(max(tem1,tem2))
            elif (aa2 == '-') and (aa1 in property_dict):
                tem1 = abs(max(property_dict.values()) - property_dict[aa1])
                tem2 = abs(min(property_dict.values()) - property_dict[aa1])
                differences.append(max(tem1,tem2))
            else:
                print(aa1,aa2)
            
    max_differences = sorted(differences, reverse=True)[:3]
    if max_differences:
        return sum(max_differences) / len(max_differences)
    else:
        return 0.0
# %%
def calculate_space_difference(row, space_dict,ref_seq):

    seq1 = row['seq_a']
    seq2 = row['seq_b']
    
    differences = []

    for aa_num in range(len(seq1)):
        if seq1[aa_num] != seq2[aa_num]:
            index = aa_num - ref_seq[:aa_num].count('-') + 1
            if index in space_dict:
                space_difference = space_dict[index]
                differences.append(space_difference)

    max_differences = sorted(differences, reverse=False)[:3]
    if max_differences:
        return sum(max_differences) / len(max_differences)
    else:
        return 0.0
# %%
def calculate_epitope_difference(row,epitope_sites):

    seq1 = row['seq_a']
    seq2 = row['seq_b']
    epitope_seq1 = [seq1[i] for i in epitope_sites]
    epitope_seq2 = [seq2[i] for i in epitope_sites]
    return sum([a != b for a, b in zip(epitope_seq1, epitope_seq2)])
# %%
space_data = pd.read_csv('space_distance.csv',index_col='AA')
space_dict = space_data.to_dict()['Distance']
data['rbd_distance'] = data.parallel_apply(calculate_space_difference,axis = 1,
                                           space_dict=space_dict,ref_seq = seqs['EPI_ISL_402129'])
# %%
properties_indexs = {'KLEP840101': {'A': 0.0, 'R': 1.0, 'N': 0.0, 'D': -1.0, 'C': 0.0, 'Q': 0.0, 'E': -1.0, 'G': 0.0, 'H': 0.0, 'I': 0.0, 'L': 0.0, 'K': 1.0, 'M': 0.0, 'F': 0.0, 'P': 0.0, 'S': 0.0, 'T': 0.0, 'W': 0.0, 'Y': 0.0, 'V': 0.0}, 'GRAR740102': {'A': 8.1, 'R': 10.5, 'N': 11.6, 'D': 13.0, 'C': 5.5, 'Q': 10.5, 'E': 12.3, 'G': 9.0, 'H': 10.4, 'I': 5.2, 'L': 4.9, 'K': 11.3, 'M': 5.7, 'F': 5.2, 'P': 8.0, 'S': 9.2, 'T': 8.6, 'W': 5.4, 'Y': 6.2, 'V': 5.9}, 'WILM950101': {'A': 0.06, 'R': -0.85, 'N': 0.25, 'D': -0.2, 'C': 0.49, 'Q': 0.31, 'E': -0.1, 'G': 0.21, 'H': -2.24, 'I': 3.48, 'L': 3.5, 'K': -1.62, 'M': 0.21, 'F': 4.8, 'P': 0.71, 'S': -0.62, 'T': 0.65, 'W': 2.29, 'Y': 1.89, 'V': 1.59}, 'RADA880106': {'A': 93.7, 'R': 250.4, 'N': 146.3, 'D': 142.6, 'C': 135.2, 'Q': 177.7, 'E': 182.9, 'G': 52.6, 'H': 188.1, 'I': 182.2, 'L': 173.7, 'K': 215.2, 'M': 197.6, 'F': 228.6, 'P': 0.0, 'S': 109.5, 'T': 142.1, 'W': 271.6, 'Y': 239.9, 'V': 157.2}, 'BULH740102': {'A': 0.691, 'R': 0.728, 'N': 0.596, 'D': 0.558, 'C': 0.624, 'Q': 0.649, 'E': 0.632, 'G': 0.592, 'H': 0.646, 'I': 0.809, 'L': 0.842, 'K': 0.767, 'M': 0.709, 'F': 0.756, 'P': 0.73, 'S': 0.594, 'T': 0.655, 'W': 0.743, 'Y': 0.743, 'V': 0.777}}

for item in tqdm(properties_indexs):
    data[item] = data.parallel_apply(calculate_property_difference,axis = 1,
                                        property_dict = properties_indexs[item])
# %%
epitopes_index = {'Epitope_A': [58, 59, 636, 637, 638, 208, 209, 211, 220, 221, 222],
                  'Epitope_B': [67, 68, 69, 70, 71, 72, 73, 74, 75, 96, 122, 142, 144, 147, 148, 149, 150, 151, 146, 152, 153, 154, 155, 176, 177, 178, 180, 182, 179, 181, 183, 184, 185, 253, 254, 255, 257, 258, 259, 260, 261, 262, 263], 'Epitope_C': [352, 382, 410, 411, 443, 445, 446, 448, 449, 451, 452, 453, 454, 456, 500, 502, 505, 506, 507, 508, 509, 510, 511], 'Epitope_D': [461, 462, 465, 475, 478, 480, 481, 482, 483, 484, 485, 486, 487, 488, 490, 491, 492, 493], 'Epitope_E': [553, 554, 555, 328, 336, 338, 366, 372, 375, 383, 385, 388, 389, 390, 391], 'Epitope_F': [610, 611, 641, 642, 664, 682, 683, 684, 685, 686, 688, 690, 692, 693, 694, 695, 661, 663, 687, 689, 691, 696, 942, 946]}

ref_seq = seqs['EPI_ISL_402129']

for epitope in tqdm(epitopes_index):
    data[epitope] = data.parallel_apply(calculate_epitope_difference,axis = 1,
                                        epitope_sites = epitopes_index[epitope])

# %%
columns = list(data)
columns.remove('seq_a')
columns.remove('seq_b')
# %%
data[columns].to_csv('./tem_result/features.csv',index = None)