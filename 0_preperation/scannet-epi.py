# %%
import os
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score


import matplotlib as mpl


from Bio.PDB import PDBParser
parser = PDBParser()
structure = parser.get_structure('7dzw', '7dzw.pdb')
alpha_C_coordinates = {}

for model in structure:
    for chain in model:
        if chain.id == 'A':
            for residue in chain:
                residue_number = residue.id[1]
                for atom in residue:
                    if atom.name == 'CA':
                        coordinates = list(atom.get_coord())
                        alpha_C_coordinates[residue_number] = coordinates
# %%
False & False,True & False,True & True
# %%
sa_data = pd.read_csv('./sasa.csv')
sorted_sa_data = sa_data.sort_values(by='aa_relative_sasa', ascending=False)
exposed_site_num = 500
top_a = list(sa_data[(sa_data['chain'] == 'A') & (sa_data['aa_relative_sasa'] > 0.3)]['aa_num'])
top_b = list(sa_data[(sa_data['chain'] == 'B') & (sa_data['aa_relative_sasa'] > 0.3)]['aa_num'])
top_c = list(sa_data[(sa_data['chain'] == 'C') & (sa_data['aa_relative_sasa'] > 0.3)]['aa_num'])

exposed_site = list(set(top_a + top_b + top_c))
len(exposed_site)
# %%
len(top_a),len(top_b),len(top_c)
# %%
# all
data = pd.read_csv('./ScanNet_results_7dzw-bepi//predictions_7dzw.csv')
data
# %%
top_a = list(data[(data['Chain'] == 'A') & (data['Binding site probability'] > 0.15)]['Residue Index'])
top_b = list(data[(data['Chain'] == 'B') & (data['Binding site probability'] > 0.15)]['Residue Index'])
top_c = list(data[(data['Chain'] == 'C') & (data['Binding site probability'] > 0.15)]['Residue Index'])

# %%
len(top_a),len(top_b),len(top_c)
# %%
epitope_sites = list(set(top_a + top_b + top_c))
# %%
print(epitope_sites     )
# %%
epitope_sites_coord = {}
for i in epitope_sites:
    if i in exposed_site:
        epitope_sites_coord[i] = alpha_C_coordinates[i]
# %%
print(epitope_sites_coord.keys())
# %%
import os
os.environ["OMP_NUM_THREADS"] = '1'
evaluation_scores = []

for k in range(5, 11):
    kmeans = KMeans(n_clusters=k, random_state=42,n_init= 'auto')
    kmeans.fit(list(epitope_sites_coord.values()))
    labels = kmeans.labels_
    score = silhouette_score(list(epitope_sites_coord.values()), labels)
    evaluation_scores.append((k, score))

best_k, best_score = max(evaluation_scores, key=lambda x: x[1])
print("\nBest k value:", best_k, "with Silhouette Score:", best_score)

k_values = [x[0] for x in evaluation_scores]
silhouette_scores = [x[1] for x in evaluation_scores]
plt.figure(figsize=(12/2.54,9/2.54))

plt.plot(k_values, silhouette_scores, marker='o',markersize = 3)
plt.xlabel('Number of clusters (k)',fontsize = 10)
plt.ylabel('Silhouette Score',fontsize = 10)
plt.xticks( fontsize=10)
plt.yticks(fontsize=10)
plt.xticks(k_values)
plt.grid(False)
plt.savefig('.//k_means.pdf',dpi = 300)
plt.show()

# %%
n_clusters = best_k
best_kmeans = KMeans(n_clusters=n_clusters, random_state=42,n_init= 'auto')
best_kmeans.fit(list(epitope_sites_coord.values()))
labels = best_kmeans.labels_
clusters = {}
for sample, label in zip(epitope_sites_coord.keys(), labels):
    if label not in clusters:
        clusters[label] = []
    clusters[label].append(sample)
epitopes_index = {}
print("Samples in each cluster:")
for cluster, samples in clusters.items():
    print("Cluster", cluster, ":", samples)
    epitopes_index[cluster] = samples
# %%
drop_sites = [556, 744, 841,40,855]

# %%
for cluster, samples in clusters.items():
    print("\'Epitope_:'", samples)
    for i in drop_sites:
        if i in samples:
            samples.remove(i)
    epitopes_index[cluster] = samples
# %%
for cluster, samples in clusters.items():
    print(samples,',')
    for i in drop_sites:
        if i in samples:
            samples.remove(i)
    epitopes_index[cluster] = samples