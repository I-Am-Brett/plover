#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import pandas as pd
import numpy as np
import argparse
import os
from collections import defaultdict
from tqdm import tqdm
import ete3

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Identify functional groups within the master tree.')
    parser.add_argument('--sisters', type=str, help='Path to the sister species TSV.')
    parser.add_argument('--master', type=str, help='Path to the master tree.')
    parser.add_argument('--reps', type=str, help='Path to the board members file.')
    parser.add_argument('--output', type=str, help='Path to the output directory.')
    parser.add_argument('--maximum', type=int, help='Maximum number of species per group.')
    args = parser.parse_args()

    # Read in the sister species file
    sister_species = pd.read_csv(args.sisters, header=None)
    sister_species.columns = ['cluster', 'species']
    # Convert to a dictionary
    sister_species_dict = defaultdict(list)
    for _, row in sister_species.iterrows():
        sister_species_dict[row['cluster']].append(row['species'])
    
    # Read in the reps file (In the format Cluster	Intra_Similar	Intra_Dissimilar	Inter_Similar) and convert to a dictionary
    reps = pd.read_csv(args.reps, index_col=0)
    reps_dict = defaultdict(list)
    for _, row in reps.iterrows():
        reps_dict[row.name].append(row['Intra_Similar'])
        reps_dict[row.name].append(row['Intra_Dissimilar'])
        reps_dict[row.name].append(row['Inter_Similar'])
    

    ###################################################
    ##### Crawl through the tree and identify functional groups #####
    ###################################################
    # Read the master file
    master_tree = ete3.Tree(args.master, format=1)
    # Get the leaf names
    leaf_names = [leaf.name for leaf in master_tree.get_leaves()]

    # Get a list of all clade names
    clade_names = []
    for node in master_tree.traverse():
        if not node.is_leaf():
            clade_names.append(node.name)
    
    # Loop through each reps cluster and identify the species in the cluster, in the tree
    # For each cluster, identify the MRCA and save the MRCA clade to a dictionary
    mrca_dict = defaultdict(list)
    for cluster in tqdm(reps_dict.keys(), desc="Finding MRCA"):
        # Get the species in the cluster
        cluster_species = sister_species_dict[cluster]
        # Get the leaves in the tree that are in the cluster
        cluster_leaves = [leaf for leaf in leaf_names if leaf in cluster_species]
        # Get the MRCA of the cluster leaves
        mrca = master_tree.get_common_ancestor(cluster_leaves)
        # Save the MRCA clade to the dictionary
        mrca_dict[cluster] = mrca.name

    # Identify all the descendants of each MRCA
    mrca_descendants = defaultdict(list)
    for cluster in tqdm(mrca_dict.keys(), desc="Finding descendants"):
        mrca = master_tree.search_nodes(name=mrca_dict[cluster])[0]
        descendants = mrca.get_descendants()
        descendants = [descendant.name for descendant in descendants]
        mrca_descendants[cluster] = descendants

    # Remove MRCAs that are descendants of other MRCAs
    to_remove = []
    for cluster in tqdm(mrca_descendants.keys(), desc="Removing MRCAs"):
        for cluster2 in mrca_descendants.keys():
            if cluster != cluster2:
                if mrca_dict[cluster] in mrca_descendants[cluster2]:
                    to_remove.append(cluster)
                    break
    for cluster in to_remove:
        mrca_dict.pop(cluster)
        mrca_descendants.pop(cluster)
    
    # Identify all the descendants of each clade
    clade_names = [clade for clade in clade_names if clade not in mrca_descendants.values()]
    clade_descendants = defaultdict(list)
    for clade in tqdm(clade_names, desc="Finding descendants"):
        clade_node = master_tree.search_nodes(name=clade)[0]
        descendants = clade_node.get_descendants()
        descendants = [descendant.name for descendant in descendants]
        clade_descendants[clade] = descendants
    
    # Remove clades that are descendants of MRCAs
    to_remove = []
    for clade in tqdm(clade_descendants.keys(), desc="Removing clades"):
        for cluster in mrca_dict.keys():
            if clade != mrca_dict[cluster]:
                if clade in mrca_descendants[cluster]:
                    to_remove.append(clade)
    for clade in to_remove:
        clade_descendants.pop(clade)
        clade_names.remove(clade)

    # Create a dictionary of all clade counts (Essentially the same as above, but for all clades)
    clade_species_counts = defaultdict(int)
    for clade in tqdm(clade_names, desc="Counting species"):
        descendant_sp = set()
        for descendant in clade_descendants[clade]:
            if descendant in leaf_names:
                # Need to go from the species name to the cluster name
                descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
                descendant_sp.update(sister_species_dict[descendant_cluster])
        clade_species_counts[clade] = len(descendant_sp)

    # Delete clades that have more than the maximum number of species
    clade_names = [clade for clade in clade_names if clade_species_counts[clade] <= args.maximum]
    # Select the most ancestral remaining clades
    to_remove = []
    for clade in tqdm(clade_names, desc="Removing clades"):
        for clade2 in clade_names:
            if clade != clade2:
                if clade in clade_descendants[clade2]:
                    to_remove.append(clade)
                    break
    for clade in to_remove:
        clade_names.remove(clade)

    # Create a dictionary of the chosen clades, and all the descendant species of those clades (including those that are not in the tree)
    chosen_clades = defaultdict(list)
    for clade in tqdm(clade_names, desc="Creating clades"):
        descendant_sp = set()
        for descendant in clade_descendants[clade]:
            if descendant in leaf_names:
                # Need to go from the species name to the cluster name
                descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
                descendant_sp.update(sister_species_dict[descendant_cluster])
        chosen_clades[clade] = list(descendant_sp)
    print(chosen_clades)
    
    # Write the clades to a file
    with open(os.path.join(args.output), 'w') as clades_file:
        for clade in chosen_clades.keys():
            for species in chosen_clades[clade]:
                clades_file.write(f"{clade},{species}\n")