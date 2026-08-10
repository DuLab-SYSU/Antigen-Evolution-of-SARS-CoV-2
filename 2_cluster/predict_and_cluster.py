# %%
import pandas as pd
import math
import joblib
from tqdm import tqdm
import numpy as np
# %%
data = pd.read_csv('./tem_result/features.csv')

rf = joblib.load('../1_model///model/Random Forest.pkl')
scaler = joblib.load('../1_model///model/scaler.pkl')
# %%
feature_name = list(rf.feature_names_in_)
x = pd.DataFrame(scaler.transform(data[feature_name]),columns=feature_name)

y = rf.predict_proba(x)
data['result'] = np.log(y[:,0]/y[:,1])

data[['strain_a','strain_b','result']].to_csv('./tem_result/predict_result.csv',index = None)
new_data = data[data['result']>0]
new_data[['strain_a','strain_b','result']].to_csv('./tem_result//rf.abc',index=None,sep = '\t')

# %%
import os, sys
import math
import matplotlib.pyplot as plt
import pandas as pd

import numpy as np
from sklearn.metrics import silhouette_score
from networkx.algorithms.community import modularity
import networkx as nx
from tqdm import tqdm
import os
import concurrent.futures
import pandas as pd
import subprocess
from concurrent.futures import ThreadPoolExecutor
import seaborn as sns

from pandarallel import pandarallel
pandarallel.initialize(nb_workers=28)
# %%
commands = []
path = './tem_result/mcl_result/'

for model in ['rf']:
    for i in range(100,500):
        out = 'out.I' + str(i)
        commands.append(f'mcl ./tem_result/{model}.abc -te 5 --abc -force-connected y -I {i/100} -o {path+out} > /dev/null 2>&1')

def run_command(command):
    try:
        print(command)
        subprocess.run(command, shell=True, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {command}")
        print(f"Error message: {e}")

with ThreadPoolExecutor(max_workers=3) as executor:
    executor.map(run_command, commands)