# %%
import os
import pandas as pd
import numpy as  np
import seaborn as sns
from tqdm import tqdm
import math
import joblib

# %%
import warnings
warnings.filterwarnings('ignore')
# %%
def read_fasta(filename):
    seqs = {}
    with open(filename,encoding='GB18030', errors='replace')as file:
        tem_seq = tem_name = ''
        for line in file:
            line = line.strip()
            if '>' in line:
                seqs[tem_name] = tem_seq
                tem_name = line[1:]
                tem_seq = ''
            else:
                tem_seq += line
    seqs[tem_name] = tem_seq
    seqs.pop('')
    return seqs
# %%
def get_antigenic_relationship(file):
    antigenic_data = pd.read_csv(file)
    antigenic_relationship = {}
    strain_a = list(antigenic_data['strain_a'])
    strain_b = list(antigenic_data['strain_b'])
    result = list(antigenic_data['result'])
    
    for i in tqdm(range(len(strain_a))):
        key = '-'.join(sorted([strain_a[i], strain_b[i]]))
        antigenic_relationship[key] = result[i]
    return antigenic_relationship
# %%
def combination(seqs,antigenic_relationship):
    
    seqs_name = list(seqs.keys())
    strain_a = []
    strain_b = []
    result = []
    for i in range(len(seqs_name)):
        for j in range(i+1,len(seqs_name)):
            strain_a.append(seqs_name[i])
            strain_b.append(seqs_name[j])
            key = '-'.join(sorted([seqs_name[i],seqs_name[j]]))
            result.append(antigenic_relationship[key])
    c  = {
        'strain_a':strain_a,
        'strain_b':strain_b,
        'result':result
    }
    data = pd.DataFrame(c)
    return data
# %%
antigenic_relationship = get_antigenic_relationship('../2///tem_result/predict_result.csv')
# %%
path = './tem_result/seqs/'
files = sorted(os.listdir(path))
len(files),files
# %%
for file in tqdm(files):
    seqs = read_fasta(path + file)
    data = combination(seqs,antigenic_relationship)
    data.to_csv(f'./tem_result/result/{file.replace('fasta','csv')}',index = None)

    new_data = data[data['result']>0]
    new_data.to_csv(f'./tem_result//result/{file.replace('fasta','abc')}',index=None,sep = '\t')

# %%
##%%
import os, sys
import math
import pandas as pd

import numpy as np
from networkx.algorithms.community import modularity
import networkx as nx
from tqdm import tqdm
import concurrent.futures
import subprocess
from concurrent.futures import ThreadPoolExecutor
import seaborn as sns

##%%
files = [i for i in os.listdir('./tem_result/result/') if 'abc' in i]
files = sorted(files)

##%%
commands = []
if 'mcl' not in os.listdir('./tem_result/'):
    os.makedirs('./tem_result/mcl')

##%%
commands = []
for file in files:
    date = file.split('.')[0]
    path = f'./tem_result/mcl//{date}/' 
    if date not in os.listdir('./tem_result/mcl/'):
        os.makedirs(path)
    
    for i in range(100,300):
        out = date + '_out.I' + str(i)
        commands.append(f'mcl ./tem_result/result/{file} -te 5 --abc -force-connected y -I {i/100} -o {path+out} > mcl_log.txt 2>&1')

##%%
def run_command(command):
    try:
        if 'I100' in command:
            print(command)
        subprocess.run(command, shell=True, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {command}")
        print(f"Error message: {e}")
# %%
with ThreadPoolExecutor(max_workers=3) as executor:
    executor.map(run_command, commands)