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

#Get the MRCAs of the clusters in the tree.
def get_mrcas(tree, clusters_to_check, sister_species_dict):
    # Get the leaf names
    leaf_names = [leaf.name for leaf in tree.get_leaves()]
    # Search for 'GCA017484205' in the tree
    
    # Get a list of all clade names
    clade_names = []
    for node in tree.traverse():
        if not node.is_leaf():
            clade_names.append(node.name)
    
    # Loop through each reps cluster and identify the species in the cluster, in the tree
    # For each cluster, identify the MRCA and save the MRCA clade to a dictionary
    mrca_dict = defaultdict(list)
    for cluster in tqdm(clusters_to_check.keys(), desc="Finding MRCA"):
        # Get the species in the cluster
        cluster_species = sister_species_dict[cluster]
        # Get the leaves in the tree that are in the cluster
        cluster_leaves = [leaf for leaf in leaf_names if leaf in cluster_species]
        # Get the MRCA of the cluster leaves
        if len(cluster_leaves) == 1:
            # If there is only one leaf, use that leaf as the MRCA
            mrca = tree.search_nodes(name=cluster_leaves[0])[0]
        else:
            # If there are multiple leaves, get the MRCA of the leaves
            mrca = tree.get_common_ancestor(cluster_leaves)
        # Save the MRCA clade to the dictionary
        mrca_dict[cluster] = mrca.name
    return mrca_dict, leaf_names, clade_names

# Get the descendants of the MRCAs
def get_descendants(tree, mrca_dict, leaf_names):
    # Loop through each MRCA and identify its descendants
    mrca_descendants = defaultdict(list)
    for cluster in tqdm(mrca_dict.keys(), desc="Finding descendants"):
        # Get the MRCA clade
        mrca_clade = mrca_dict[cluster]
        # Get the leaves in the tree that are in the MRCA clade
        mrca_node = tree.search_nodes(name=mrca_clade)[0]
        descendants = mrca_node.get_descendants()
        descendants = [descendant.name for descendant in descendants]
        # Save the descendants to the dictionary
        mrca_descendants[cluster] = descendants
    
    return mrca_descendants

# Count all descendants of the MRCAs (including the sister species the reps represent)
def get_descendant_counts(mrca_descendants, leaf_names, sister_species, sister_species_dict):
    mrca_descendant_counts = defaultdict(int)
    for cluster in tqdm(mrca_descendants.keys(), desc="Counting species"):
        descendant_sp = set()
        for descendant in mrca_descendants[cluster]:
            if descendant in leaf_names:
                # Need to go from the species name to the cluster name
                descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
                descendant_sp.update(sister_species_dict[descendant_cluster])
        mrca_descendant_counts[cluster] = len(descendant_sp)
    return mrca_descendant_counts

# Remove reps that are too far separated from the inter-similar rep in the tree
def identify_and_remove_wom_reps(tree, reps_dict, mrca_descendant_counts, offending_mrcas, leaf_names):
    worst_offending_mrca = max(offending_mrcas, key=lambda x: mrca_descendant_counts[x])
    wom_reps = reps_dict[worst_offending_mrca][1], reps_dict[worst_offending_mrca][2]
    wom_reps_leaves = []
    for leaf in leaf_names:
        if leaf in wom_reps:
            wom_reps_leaves.append(leaf)
    leaves_to_keep = [leaf for leaf in leaf_names if leaf not in wom_reps_leaves]
    original_root_name = tree.get_root().name
    tree.prune(leaves_to_keep)
    tree.get_tree_root().name = original_root_name
    return tree

# Make sure the reps aren't too separated + do basic descendant counting + get leaf names
def prepare_tree(tree, reps_dict, sister_species_dict, sister_species):
    tree_prepared = False
    first_turn = True
    clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()}

    while not tree_prepared:

        if not first_turn:
            mrca_descendant_counts = get_descendant_counts(mrca_descendants, leaf_names, sister_species, sister_species_dict)
            offending_mrcas = [mrca for mrca in mrca_descendant_counts.keys() if mrca_descendant_counts[mrca] > args.maximum]
            # Get the cluster names of the offending MRCAs
            offending_clusters = [cluster for cluster in mrca_descendant_counts.keys() if mrca_descendant_counts[cluster] > args.maximum]
            # Get the cluster with the highest number of descendants
            #print(mrca_descendant_counts)

            #print(f"Offending clusters: {offending_clusters}")
            if len(offending_mrcas) == 0:
                tree_prepared = True
                # Save the tree to file (f"{args.output}_tree.nwk")
                tree.write(format=1, outfile=f"{args.output_tree}.nwk", format_root_node=True)
                clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()} # Reset to all the clusters for final clade count steps.
            else:
                print(f"Identified {len(offending_mrcas)} clusters that are too separated.")
                tree = identify_and_remove_wom_reps(tree, reps_dict, mrca_descendant_counts, offending_mrcas, leaf_names)
                # Make clusters to check just the offending clusters, minus the worst offending cluster (which has been dealt with)
                worst_offending_cluster = max(offending_clusters, key=lambda x: mrca_descendant_counts[x])
                print(f"Removing {worst_offending_cluster} from the tree.")
                clusters_to_check = {cluster: reps_dict[cluster] for cluster in offending_clusters if cluster != worst_offending_cluster}
        else:
            first_turn = False

        mrca_dict, leaf_names, clade_names = get_mrcas(tree, clusters_to_check, sister_species_dict)
        mrca_descendants = get_descendants(tree, mrca_dict, leaf_names)

    return tree, mrca_dict, leaf_names, clade_names, mrca_descendants

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Identify functional groups within the master tree.')
    parser.add_argument('--sisters', type=str, help='Path to the sister species TSV.')
    parser.add_argument('--master', type=str, help='Path to the master tree.')
    parser.add_argument('--reps', type=str, help='Path to the board members file.')
    parser.add_argument('--output-clades', type=str, help='Path to the output directory.')
    parser.add_argument('--output-tree', type=str, help='Path to the output tree.')
    parser.add_argument('--maximum', type=int, help='Maximum number of species per group.')
    parser.add_argument('--outgroup', type=str, help='Name of the outgroup species.')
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

    # If the outgroup is specified, set it as the outgroup
    if args.outgroup:
        master_tree.write(format=1, outfile=f"{args.output_tree}.unrooted.nwk", format_root_node=True)
        master_tree.set_outgroup(master_tree.search_nodes(name=args.outgroup)[0])
    master_tree, mrca_dict, leaf_names, clade_names, mrca_descendants = prepare_tree(master_tree, reps_dict, sister_species_dict, sister_species)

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
    to_remove = list(set(to_remove))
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
    with open(os.path.join(f"{args.output_clades}"), 'w') as clades_file:
        for clade in chosen_clades.keys():
            for species in chosen_clades[clade]:
                clades_file.write(f"{clade},{species}\n")
