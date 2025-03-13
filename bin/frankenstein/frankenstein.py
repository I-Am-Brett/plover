import pandas as pd
from collections import defaultdict, Counter
from tqdm import tqdm
import os
import argparse
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade

parser = argparse.ArgumentParser(description='Replace species in a Newick tree with inferred species trees from clusters')
parser.add_argument('--input', type=str, required=True, help='Path to the tree folder')
parser.add_argument('--clusters', type=str, required=True, help='Path to the clusters TSV file')
parser.add_argument('--output', type=str, required=True, help='Path to the output folder tree')
parser.add_argument('--outgroups', type=str, required=True, help='Path to the outgroups TSV file')
args = parser.parse_args()

# Load the master tree
master_tree = Phylo.read(os.path.join(args.input, 'master', 'species_trees', 'inferred_species_tree.newick'), "newick")

# Read the clusters file
clusters = pd.read_csv(args.clusters)

# Create a counter of genomes in each cluster
cluster_dict = defaultdict(list)
for _, rows in clusters.iterrows():
    cluster_dict[rows['Cluster']].append(rows['Genome'])

# If there is only one cluster, then the master tree is automatically the species tree
if len(cluster_dict.keys()) == 1:
    Phylo.write(master_tree, os.path.join(args.output), 'newick')

# Identify clusters with only two species
clusters_with_only_2_species = {cluster: genomes for cluster, genomes in cluster_dict.items() if len(genomes) == 2}

# Open the outgroups file
outgroups = pd.read_csv(args.outgroups)

# Identify the trees in the input folder. In the structure {input}/{cluster}/species_trees/inferred_species_tree.nwk
all_trees = {cluster: os.path.join(args.input, cluster, 'species_trees', 'inferred_species_tree.newick') for cluster in cluster_dict.keys() if os.path.exists(os.path.join(args.input, cluster, 'species_trees', 'inferred_species_tree.newick'))} 
# Loop through each cluster
# Load the cluster tree
# Root by the outgroup, then prune it off
# In the master tree is a species just labelled as "Cluster{cluster}", replace it with the cluster tree

for cluster in tqdm(all_trees.keys(), desc = "Pruning and grafting trees together"):
    cluster_tree = Phylo.read(all_trees[cluster], 'newick')
    if int(cluster) in outgroups['Cluster'].values:
        outgroup = outgroups[outgroups['Cluster'] == int(cluster)]['Outgroup'].values[0]
        cluster_tree.root_with_outgroup(outgroup)
        cluster_tree.prune(outgroup)
        for clade in master_tree.get_terminals():
            if clade.name == f'Cluster{cluster}':
                clade.clades = cluster_tree.clade
                break

# Loop through the master tree and identify any species that are part of a cluster with only two species
# If so, arbitrarily turn that one species into a bifurcation with the other species
for clade in tqdm(master_tree.get_terminals(), desc = "Arbitrarily grafting species pairs together"):
    for cluster, genomes in clusters_with_only_2_species.items():
        if clade.name == f'Cluster{cluster}':
            genome1, genome2 = genomes
            clade.clades = [Clade(name=genome1.name), genome2(name=other_genome)]
            break

# Write the final tree
Phylo.write(master_tree, os.path.join(args.output), 'newick')