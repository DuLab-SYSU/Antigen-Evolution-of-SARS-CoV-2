import random
import numpy as np
import pandas as pd
import seaborn as sns
from tqdm import tqdm
from sklearn.preprocessing import StandardScaler, MinMaxScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import classification_report, roc_auc_score
from sklearn.model_selection import train_test_split, cross_val_score, GridSearchCV, KFold
import shap

import warnings

warnings.filterwarnings("ignore", category=FutureWarning)

data = pd.read_csv('./data_duplicate.csv')
data.head()

from Bio import SeqIO


def read_fasta(fasta_file):
    return {
        record.id: str(record.seq)
        for record in SeqIO.parse(fasta_file, "fasta")
    }


# 使用示例
seq_dict = read_fasta("./seq_in_num_maffted.fasta")

seq_a = list(data['sera_seq_align'])
seq_b = list(data['test_seq_align'])
y = list(data['y'])
ref_seq = seq_dict['ref']

epitopes_origin = [
    [59, 60, 630, 631, 632, 208, 209, 211, 217, 218, 219],
    [68, 69, 70, 71, 72, 73, 74, 75, 76, 97, 123, 143, 145, 147, 148, 149, 150, 151, 146, 152, 153, 154, 155, 176, 177,
     178, 180, 182, 179, 181, 183, 184, 185, 247, 248, 249, 251, 252, 253, 254, 255, 256, 257],
    [113, 114, 115, 124, 136, 161, 162, 163, 169, 171, 172, 173, 174, 175, 231, 164, 165, 166, 167],
    [346, 376, 404, 405, 437, 439, 440, 442, 443, 445, 446, 447, 448, 450, 494, 496, 499, 500, 501, 502, 503, 504, 505],
    [455, 456, 459, 469, 472, 474, 475, 476, 477, 478, 479, 480, 481, 482, 484, 485, 486, 487],
    [547, 548, 549, 322, 330, 332, 360, 366, 369, 377, 379, 382, 383, 384, 385],
    [604, 605, 635, 636, 658, 676, 677, 678, 679, 680, 682, 684, 686, 687, 688, 689, 655, 657, 681, 683, 685, 690, 936,
     940],
    [1114, 1142, 1143, 1146, 1145, 1147],
]

mapping = {}
residue_num = 0
for alignment_index, aa in enumerate(ref_seq):
    if aa != '-':
        residue_num += 1
        mapping[residue_num] = alignment_index

epitopes = []
for epitope in epitopes_origin:
    converted = []
    for residue in epitope:
        converted.append(mapping[residue])
    epitopes.append(converted)
print("epitopes = [")
for epitope in epitopes:
    print("    " + str(epitope) + ",")
print("]")

epitopes = [
    [62, 63, 636, 637, 638, 211, 212, 214, 223, 224, 225],
    [71, 72, 73, 74, 75, 76, 77, 78, 79, 100, 126, 146, 148, 150, 151, 152, 153, 154, 149, 155, 156, 157, 158, 179, 180,
     181, 183, 185, 182, 184, 186, 187, 188, 253, 254, 255, 257, 258, 259, 260, 261, 262, 263],
    [116, 117, 118, 127, 139, 164, 165, 166, 172, 174, 175, 176, 177, 178, 237, 167, 168, 169, 170],
    [352, 382, 410, 411, 443, 445, 446, 448, 449, 451, 452, 453, 454, 456, 500, 502, 505, 506, 507, 508, 509, 510, 511],
    [461, 462, 465, 475, 478, 480, 481, 482, 483, 484, 485, 486, 487, 488, 490, 491, 492, 493],
    [553, 554, 555, 328, 336, 338, 366, 372, 375, 383, 385, 388, 389, 390, 391],
    [610, 611, 641, 642, 664, 682, 683, 684, 685, 686, 688, 690, 692, 693, 694, 695, 661, 663, 687, 689, 691, 696, 942,
     946],
    [1120, 1148, 1149, 1152, 1151, 1153],
]

epitopes_index = {}
epitope_number = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
number = 0
for i in range(len(epitopes)):
    epitopes_index['Epitope_' + epitope_number[number]] = epitopes[i]
    number += 1

# In[8]:


print(epitopes_index)

epitopes_index = {'Epitope_A': [62, 63, 636, 637, 638, 211, 212, 214, 223, 224, 225],
                  'Epitope_B': [71, 72, 73, 74, 75, 76, 77, 78, 79, 100, 126, 146, 148, 150, 151, 152, 153, 154, 149,
                                155, 156, 157, 158, 179, 180, 181, 183, 185, 182, 184, 186, 187, 188, 253, 254, 255,
                                257, 258, 259, 260, 261, 262, 263],
                  # 'Epitope_C': [116, 117, 118, 127, 139, 164, 165, 166, 172, 174, 175, 176, 177, 178, 237, 167, 168, 169, 170],
                  'Epitope_C': [352, 382, 410, 411, 443, 445, 446, 448, 449, 451, 452, 453, 454, 456, 500, 502, 505,
                                506, 507, 508, 509, 510, 511],
                  'Epitope_D': [461, 462, 465, 475, 478, 480, 481, 482, 483, 484, 485, 486, 487, 488, 490, 491, 492,
                                493],
                  'Epitope_E': [553, 554, 555, 328, 336, 338, 366, 372, 375, 383, 385, 388, 389, 390, 391],
                  'Epitope_F': [610, 611, 641, 642, 664, 682, 683, 684, 685, 686, 688, 690, 692, 693, 694, 695, 661,
                                663, 687, 689, 691, 696, 942, 946],
                  # 'Epitope_H': [1120, 1148, 1149, 1152, 1151, 1153]
                  }


# In[11]:


def calculate_epitope_difference(seq1, seq2, epitope_sites):
    epitope_seq1 = [seq1[i] for i in epitope_sites]
    epitope_seq2 = [seq2[i] for i in epitope_sites]
    return sum([a != b for a, b in zip(epitope_seq1, epitope_seq2)])


for key in epitopes_index:
    tmp_dif = []
    for seq in range(len(seq_a)):
        seq1 = seq_a[seq]
        seq2 = seq_b[seq]
        tmp_dif.append(calculate_epitope_difference(seq1, seq2, epitopes_index[key]))
    data[key] = tmp_dif

properties_indexs = {
    'KLEP840101': {'A': 0.0, 'R': 1.0, 'N': 0.0, 'D': -1.0, 'C': 0.0, 'Q': 0.0, 'E': -1.0, 'G': 0.0, 'H': 0.0, 'I': 0.0,
                   'L': 0.0, 'K': 1.0, 'M': 0.0, 'F': 0.0, 'P': 0.0, 'S': 0.0, 'T': 0.0, 'W': 0.0, 'Y': 0.0, 'V': 0.0},
    'GRAR740102': {'A': 8.1, 'R': 10.5, 'N': 11.6, 'D': 13.0, 'C': 5.5, 'Q': 10.5, 'E': 12.3, 'G': 9.0, 'H': 10.4,
                   'I': 5.2, 'L': 4.9, 'K': 11.3, 'M': 5.7, 'F': 5.2, 'P': 8.0, 'S': 9.2, 'T': 8.6, 'W': 5.4, 'Y': 6.2,
                   'V': 5.9},
    'WILM950101': {'A': 0.06, 'R': -0.85, 'N': 0.25, 'D': -0.2, 'C': 0.49, 'Q': 0.31, 'E': -0.1, 'G': 0.21, 'H': -2.24,
                   'I': 3.48, 'L': 3.5, 'K': -1.62, 'M': 0.21, 'F': 4.8, 'P': 0.71, 'S': -0.62, 'T': 0.65, 'W': 2.29,
                   'Y': 1.89, 'V': 1.59},
    'RADA880106': {'A': 93.7, 'R': 250.4, 'N': 146.3, 'D': 142.6, 'C': 135.2, 'Q': 177.7, 'E': 182.9, 'G': 52.6,
                   'H': 188.1, 'I': 182.2, 'L': 173.7, 'K': 215.2, 'M': 197.6, 'F': 228.6, 'P': 0.0, 'S': 109.5,
                   'T': 142.1, 'W': 271.6, 'Y': 239.9, 'V': 157.2},
    'BULH740102': {'A': 0.691, 'R': 0.728, 'N': 0.596, 'D': 0.558, 'C': 0.624, 'Q': 0.649, 'E': 0.632, 'G': 0.592,
                   'H': 0.646, 'I': 0.809, 'L': 0.842, 'K': 0.767, 'M': 0.709, 'F': 0.756, 'P': 0.73, 'S': 0.594,
                   'T': 0.655, 'W': 0.743, 'Y': 0.743, 'V': 0.777}}


def calculate_property_difference(seq1, seq2, property_dict):
    differences = []
    for aa1, aa2 in zip(seq1, seq2):
        if (aa1 != aa2):
            if (aa1 in property_dict) and (aa2 in property_dict):
                property_difference = abs(float(property_dict[aa1]) - float(property_dict[aa2]))
                differences.append(property_difference)
            elif (aa1 == '-') and (aa2 in property_dict):
                tem1 = abs(max(property_dict.values()) - property_dict[aa2])
                tem2 = abs(min(property_dict.values()) - property_dict[aa2])
                differences.append(max(tem1, tem2))
            elif (aa2 == '-') and (aa1 in property_dict):
                tem1 = abs(max(property_dict.values()) - property_dict[aa1])
                tem2 = abs(min(property_dict.values()) - property_dict[aa1])
                differences.append(max(tem1, tem2))
            elif (aa1 == 'X') and (aa2 in property_dict):
                property_difference = abs(sum(property_dict.values()) / 20 - property_dict[aa2])
                differences.append(property_difference)
            elif (aa2 == 'X') and (aa1 in property_dict):
                property_difference = abs(sum(property_dict.values()) / 20 - property_dict[aa1])
                differences.append(property_difference)
            else:
                print(aa1, aa2)

    max_differences = sorted(differences, reverse=True)[:3]
    if max_differences:
        return sum(max_differences) / len(max_differences)
    else:
        return 0.0


for key in properties_indexs:
    tmp_dif = []
    for seq in range(len(seq_a)):
        seq1 = seq_a[seq]
        seq2 = seq_b[seq]
        tmp_dif.append(calculate_property_difference(seq1, seq2, properties_indexs[key]))
    data[key] = tmp_dif
data


# In[17]:


def calculate_space_difference(seq1, seq2, space_dict, ref_seq):
    differences = []

    for aa_num in range(len(seq1)):
        if seq1[aa_num] != seq2[aa_num]:
            index = aa_num - ref_seq[:aa_num].count('-') + 1
            if index in space_dict:
                space_difference = space_dict[index]
                differences.append(space_difference)

    # 找出差异最大的三个氨基酸性质差异值
    max_differences = sorted(differences, reverse=False)[:3]
    if max_differences:
        return sum(max_differences) / len(max_differences)
    else:
        # max_dict is 99
        return 100


space_data = pd.read_csv('../0_preperation/space_dict/space_distance.csv', index_col='AA')
space_dict = space_data.to_dict()['Distance']

rbd_distance = []
for i in range(len(seq_a)):
    rbd_distance.append(calculate_space_difference(seq_a[i], seq_b[i], space_dict, ref_seq))

data['rbd_distance'] = rbd_distance

data.to_csv('data_features.csv', index=None)
