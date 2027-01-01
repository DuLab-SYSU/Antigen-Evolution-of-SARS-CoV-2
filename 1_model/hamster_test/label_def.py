import pandas as pd

# In[3]:


data = pd.read_csv('./data_align.csv')

data['homo'] = data['seta_seq'] == data['test_seq']

a = data[data['homo']]
homo_titer = dict(zip(a['seta_seq'], a['titer']))

data['homo_titer'] = data['seta_seq'].map(homo_titer)

data = data.dropna(subset=['homo_titer'])

data['ratio'] = data['homo_titer'] / data['titer']  # 同源/异源

data['y'] = [0 if (i > 0.25) and (i < 4) else 1 for i in data['ratio']]

data = data[data['seta_seq'] != data['test_seq']]
data.shape

data['pair_key'] = data.apply(
    lambda r: '||'.join(sorted([r['sera_seq_align'], r['test_seq_align']])),
    axis=1
)

n_label = data.groupby('pair_key')['y'].transform('nunique')
conflict = data[n_label > 1]
consistent = data[n_label == 1]

data_dedup = consistent.drop_duplicates(subset='pair_key', keep='first')

data_dedup.to_csv('data_duplicate.csv', index=False)
