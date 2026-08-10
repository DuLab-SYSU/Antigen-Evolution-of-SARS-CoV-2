# %%
import freesasa
import csv
import pandas as pd
# %%
structure = freesasa.Structure("7dzw.pdb")
result = freesasa.calc(structure)
# %%
relative_area = result.residueAreas()
relative_sasa = {}
# %%
chain_num = []
aa_num = []
aa_type = []
aa_sasa = []
aa_relative_sasa = []
for chain in relative_area:
    chain_relative = relative_area[chain]

    for residue in chain_relative:
        chain_num.append(chain)
        aa_num.append(residue)
        aa_type.append(chain_relative[residue].residueType)
        aa_relative_sasa.append(chain_relative[residue].relativeTotal)
        aa_sasa.append(chain_relative[residue].total)
# %%
c = {
    'chain':chain_num,
    'aa_num':aa_num,
    'aa':aa_type,
    'aa_relative_sasa':aa_relative_sasa,
    'aa_sasa':aa_sasa
    
}
data = pd.DataFrame(c)
data.to_csv('./sasa.csv',index=False)
