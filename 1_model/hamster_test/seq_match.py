gisaid_accs = set()
with open('./gisaid.txt') as file:
    for line in file:
        gisaid_accs.add(line.strip())

import os
from tqdm import tqdm


def read_fasta(filename, gisaid_accs):
    remaining = set(gisaid_accs)
    sequences = {}
    seq_id = None
    all_found = False

    total = os.path.getsize(filename)
    with open(filename, "rb") as f, tqdm(
            total=total, unit="B", unit_scale=True, unit_divisor=1024,
            desc="Reading FASTA",
            bar_format="{l_bar}{bar}| {n_fmt}/{total_fmt} "
                       "[{elapsed}<{remaining}, {rate_fmt}]",
    ) as pbar:
        for raw in f:
            pbar.update(len(raw))
            line = raw.decode(errors="ignore").strip()

            if line.startswith(">"):
                if all_found:
                    break

                seq_id = line[1:].split("|")[3]
                if seq_id in remaining:
                    sequences[seq_id] = []
                    remaining.discard(seq_id)
                    if not remaining:
                        all_found = True
                else:
                    seq_id = None

            elif seq_id is not None:
                sequences[seq_id].append(line)

    if remaining:
        print(f"Warning: {len(remaining)} accession(s) not found: {sorted(remaining)}")

    return {sid: "".join(parts) for sid, parts in sequences.items()}


seqs = read_fasta('D:/spikeprot0723/spikeprot0723.fasta', gisaid_accs)


def read_fasta(filename):
    sequences = {}
    seq_id = None

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                seq_id = line[1:]
                sequences[seq_id] = ""
            else:

                sequences[seq_id] += line

    return sequences


genbank_seq = read_fasta('./sequence (5).txt')

import re

gene_set = set()
protein_set = set()
for header in genbank_seq:
    gene_match = re.search(r'\[gene=([^\]]+)\]', header)
    protein_match = re.search(r'\[protein=([^\]]+)\]', header)

    if gene_match:
        gene_set.add(gene_match.group(1))

    if protein_match:
        protein_set.add(protein_match.group(1))

print(gene_set)
print(protein_set)

genbank_S_seq = {}
for i in genbank_seq:
    if ('gene=S' in i) or ('surface glycoprotein' in i):
        genbank_S_seq[i[i.index('|') + 1:i.index('.')]] = genbank_seq[i]

genebank_accs = set()
with open('./genebank.txt') as file:
    for line in file:
        genebank_accs.add(line.strip())

for i in genebank_accs:
    if i not in genbank_S_seq:
        print(i)

genbank_S_seq['MN985325.1'] = genbank_S_seq['MN985325']

all_seq = {}
all_seq.update(seqs)
all_seq.update(genbank_S_seq)

import pandas as pd

data = pd.read_csv('data_for_match.csv')
data

data['seta_seq'] = data['sera_id'].map(all_seq)

data['test_seq'] = data['test_id'].map(all_seq)

data.to_csv('data_matched.csv', index=False)
