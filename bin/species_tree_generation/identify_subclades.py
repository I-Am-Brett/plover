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
import logging
import datetime
from make_gene_matrix import make_matrix
from scipy.sparse import csr_matrix
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

#########################
##### BASIC FUNCTIONS #####
#########################

def find_cluster_from_species(species, sister_species_dict):
    """
    Finds the cluster that a species belongs to.
    Returns the cluster name.
    """
    for cluster, species_list in sister_species_dict.items():
        if species in species_list:
            return cluster
    return None

#####################
##### LOAD INPUTS #####
#####################

def get_sister_species_dict(sisters_file):
    """
    Reads a TSV file containing sister species information and returns a dictionary mapping clusters to their species.
    """
    sister_species = pd.read_csv(sisters_file, header=None)
    sister_species.columns = ['cluster', 'species']
    
    # Convert to a dictionary
    sister_species_dict = defaultdict(list)
    for _, row in sister_species.iterrows():
        sister_species_dict[row['cluster']].append(row['species'])
    
    return sister_species_dict

def make_dice_dist_matrix(matrix):
    """
    Computes the Dice distance matrix from a binary matrix.
    The matrix is expected to be a binary matrix where rows are genes and columns are species.
    """
    logging.info("Calculating Dice distance matrix to assess the 'most representative' rep of each cluster.")
    sparse_matrix = csr_matrix(matrix)
    intersect = sparse_matrix.T @ sparse_matrix
    rowsum = sparse_matrix.sum(axis=0).A1
    numerator = 2 * intersect.toarray()
    denominator = rowsum[:, None] + rowsum[None, :]
    dice_sim = numerator / denominator
    dice_dist = 1 - dice_sim
    np.fill_diagonal(dice_dist, 0.0)
    return dice_dist

def get_reps_dict(reps_file, binary_matrix, sisters_dict, all_species):
    """
    Reads a TSV file containing representative species information and returns a dictionary mapping clusters to their representatives.
    """
    reps = pd.read_csv(reps_file)
    reps_dict = defaultdict(list)
    
    # Create a dictionary of representatives
    for _, row in reps.iterrows():
        cluster = row["cluster_id"]
        species = row["representative"]
        reps_dict[cluster].append(species)
    
    # Build a dice-distance matrix from the binary matrix
    dice_dist_matrix = make_dice_dist_matrix(binary_matrix)

    # Loop through each cluster and identify which representative has the most inter-cluster similarity.
    true_reps = {}
    all_species_indices = {species: idx for idx, species in enumerate(tqdm(all_species, desc="Identifying the singular true representative per cluster"))}
    for cluster, representatives in reps_dict.items():
        if len(representatives) < 2:
            true_reps[cluster] = representatives[0]
        else:
            # Get the indices of the representatives in the binary matrix
            rep_indices = [all_species_indices[rep] for rep in representatives]
            sister_species_indices = [all_species_indices[sp] for sp in sisters_dict[cluster]]

            # Calculate the average distance between the representatives and the sister species
            inter_similarities = []
            #sister_species_matrix = dice_dist_matrix[np.ix_(sister_species_indices, sister_species_indices)]
            for rep_idx in rep_indices:
                #rep_similarities = sister_species_matrix[rep_idx, :][:, sister_species_indices]
                #inter_similarities.append(np.mean(rep_similarities))
                rep_to_sisters = dice_dist_matrix[rep_idx, sister_species_indices]
                inter_similarities.append(np.mean(rep_to_sisters))
            # Find the representative with the highest inter-cluster similarity
            max_sim_index = np.argmax(inter_similarities)
            true_reps[cluster] = representatives[max_sim_index]

    return reps_dict, true_reps

#####################################################
##### PREPARE THE TREE BY FIXING OVERLY SEPARATED REPS #####
#####################################################

def get_mrcas(tree, clusters_to_check, sister_species_dict):
    """
    Identifies the Most Recent Common Ancestor (MRCA) for each cluster in the tree.
    Returns a dictionary of MRCAs, leaf names, and clade names.
    """

    # Get the leaf names
    leaf_names = [leaf.name for leaf in tree.get_leaves()]
    ##print(leaf_names)
    
    # Get a list of all clade names
    clade_names = []
    for node in tree.traverse():
        if not node.is_leaf():
            clade_names.append(node.name)
    
    # Loop through each reps cluster and identify the reps' leaves in the tree, then find the MRCAs
    mrca_dict = defaultdict(list)
    for cluster in tqdm(clusters_to_check.keys(), desc="Finding MRCAs"):
        cluster_species = sister_species_dict[cluster]
        #print(sister_species_dict) #### 59: ['MT774393', 'MZ130487', 'MZ130489', 'MZ130490'],
        cluster_leaves = [leaf for leaf in leaf_names if leaf in cluster_species]
        logging.info(f"Cluster {cluster} ... {cluster_leaves}")
        if len(cluster_leaves) == 1:
            mrca = tree.search_nodes(name=cluster_leaves[0])[0]
        else:
            mrca = tree.get_common_ancestor(cluster_leaves)
        mrca_dict[cluster] = mrca.name

    return mrca_dict, leaf_names, clade_names

def get_descendants(tree, mrca_dict, leaf_names):
    """
    Gets the descendants of each MRCA in the tree.
    Returns a dictionary where keys are MRCA names and values are lists of descendant leaf names.
    """

    # Loop through each MRCA and identify its descendants
    mrca_descendants = defaultdict(list)
    for cluster, mrca_name in tqdm(mrca_dict.items(), desc="Finding descendants"):
        mrca_node = tree.search_nodes(name=mrca_name)[0]
        descendants = mrca_node.get_descendants()
        descendants = [descendant.name for descendant in descendants if descendant.name in leaf_names]
        mrca_descendants[cluster] = descendants

    return mrca_descendants

def get_descendant_counts(mrca_descendants, leaf_names, sister_species_dict):
    """
    Counts the number of unique species represented by the descendants of each MRCA.
    Returns a dictionary where keys are MRCA names and values are counts of unique species.
    """

    mrca_descendant_counts = defaultdict(int)
    for cluster, descendants in tqdm(mrca_descendants.items(), desc="Counting MRCA descendants"):
        descendant_sp = set()
        for descendant in descendants:
            if descendant in leaf_names:
                descendant_cluster = find_cluster_from_species(descendant, sister_species_dict)
                descendant_sp.update(str(descendant_cluster))
        mrca_descendant_counts[cluster] = len(descendant_sp)
    
    return mrca_descendant_counts

def identify_and_remove_worst_offending_reps(tree, reps_dict, true_reps, mrca_descendant_counts, offending_mrcas, leaf_names):
    """
    Identifies and removes the worst offending representatives from the tree based on their separation.
    Returns the modified tree.
    """
    worst_offending_cluster = max(offending_mrcas, key=lambda x: mrca_descendant_counts[x])
    worst_offending_reps = [rep for rep in reps_dict[worst_offending_cluster] if rep != true_reps[worst_offending_cluster]]
    
    worst_offending_leaves = [leaf for leaf in leaf_names if leaf in worst_offending_reps]
    leaves_to_keep = [leaf for leaf in leaf_names if leaf not in worst_offending_leaves]
    
    original_root_name = tree.get_root().name
    tree.prune(leaves_to_keep)
    tree.get_tree_root().name = original_root_name
    
    return tree

def prepare_tree(tree, reps_dict, true_reps, sister_species_dict):
    """
    Prepares the tree by identifying and removing overly separated representatives.
    Returns the modified tree, a dictionary of MRCAs, leaf names, clade names, and MRCAs descendants.
    """
    tree_prepared = False
    first_turn = True
    clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()}

    while not tree_prepared:
        if not first_turn:
            # Get the MRCA descendants and their counts
            mrca_descendant_counts = get_descendant_counts(mrca_descendants, leaf_names, sister_species_dict)
            offending_mrcas = [mrca for mrca in mrca_descendant_counts.keys() if mrca_descendant_counts[mrca] > args.maximum]
            offending_clusters = [cluster for cluster in mrca_descendant_counts.keys() if mrca_descendant_counts[cluster] > args.maximum]
        
            if len(offending_mrcas) == 0:
                tree_prepared = True
                tree.write(format=1, outfile=f"{args.output_tree}", format_root_node=True)
                clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()} # Reset to all the clusters for final clade count.
            else:
                logging.info(f"Identified {len(offending_mrcas)} clusters that are too separated.")
                tree = identify_and_remove_worst_offending_reps(tree, reps_dict, true_reps, mrca_descendant_counts, offending_mrcas, leaf_names)
                worst_offending_cluster = max(offending_clusters, key=lambda x: mrca_descendant_counts[x])
                clusters_to_check = {cluster: reps_dict[cluster] for cluster in offending_clusters if cluster != worst_offending_cluster}
        else:
            first_turn = False
        
        mrca_dict, leaf_names, clade_names = get_mrcas(tree, clusters_to_check, sister_species_dict)
        mrca_descendants = get_descendants(tree, mrca_dict, leaf_names)
    
    return tree, mrca_dict, leaf_names, clade_names, mrca_descendants

############################################
##### MAIN SUBCLADE IDENTIFICATION PROCESS #####
############################################

def remove_nested_mrcas(mrca_dict, mrca_descendants):
    """
    Removes MRCAs that are descendants of other MRCAs.
    Returns a modified dictionary of MRCAs and their descendants.
    """

    to_remove = []
    for cluster1 in tqdm(mrca_descendants.keys(), desc="Removing nested MRCAs"):
        for cluster2 in mrca_descendants.keys():
            if cluster1 != cluster2:
                if mrca_dict[cluster1] in mrca_descendants[cluster2]:
                    to_remove.append(cluster1)
                    break
    for cluster in to_remove:
        mrca_dict.pop(cluster)
        mrca_descendants.pop(cluster)
    
    return mrca_dict, mrca_descendants

def get_clade_descendants(tree, clade_names, mrca_descendants):
    """
    Identifies the descendants of each clade in the tree.
    Returns a dictionary where keys are clade names and values are lists of descendant leaf names.
    """

    clade_names = [clade for clade in clade_names if clade not in mrca_descendants.values()]
    clade_descendants = defaultdict(list)
    for clade in tqdm(clade_names, desc="Finding clade descendants"):
        clade_node = tree.search_nodes(name=clade)[0]
        descendants = clade_node.get_descendants()
        descendants = [descendant.name for descendant in descendants]
        clade_descendants[clade] = descendants
    
    return clade_descendants

def remove_nested_clades(clade_names, clade_descendants, mrca_dict, mrca_descendants):
    """
    Removes clades that are descendants of other MRCAs.
    Returns modified lists of clade names and their descendants.
    """
    to_remove = []
    for clade in tqdm(clade_descendants.keys(), desc="Removing nested clades"):
        for cluster in mrca_dict.keys():
            if clade != mrca_dict[cluster]:
                if clade in mrca_descendants[cluster]:
                    to_remove.append(clade)
    to_remove = list(set(to_remove))
    for clade in to_remove:
        clade_descendants.pop(clade)
        clade_names.remove(clade)

    return clade_names, clade_descendants

def get_clade_counts(clade_names, clade_descendants, leaf_names, sister_species_dict):
    """
    Creates a dictionary of clade counts, where keys are clade names and values are counts of species in each clade.
    """
    clade_species_counts = defaultdict(int)
    #fake_leaf_names = [leaf.strip("'") for leaf in leaf_names]  # Remove quotes from leaf names
    for clade in tqdm(clade_names, desc="Counting species in clades"):
        descendant_clusters = set()
        for descendant in clade_descendants[clade]:
            if descendant in leaf_names:
                # Need to go from the species name to the cluster name
                descendant_cluster = find_cluster_from_species(descendant, sister_species_dict)
                #print(descendant_cluster)
                descendant_clusters.add(descendant_cluster)
        #print(descendant_clusters)
        descendant_species = []
        for descendant_cluster in descendant_clusters:
            descendant_species.extend(sister_species_dict[descendant_cluster])
        #print(descendant_species)
        #print(clade)
        #exit(1)
        print(descendant_species)
        clade_species_counts[clade] = len(descendant_species)

    return clade_species_counts

def delete_clades_over_maximum(clade_names, clade_descendants, clade_species_counts, maximum):
    """
    Deletes clades that have more than the maximum number of species.
    Returns a modified list of clade names.
    """

    clade_names = [clade for clade in clade_names if clade_species_counts[clade] <= maximum]
    to_remove = []
    for clade1 in tqdm(clade_names, desc="Deleting clades over maximum"):
        for clade2 in clade_names:
            if clade1 != clade2 and clade1 in clade_descendants[clade2]:
                to_remove.append(clade1)
                break
    for clade in to_remove:
        clade_names.remove(clade)
    
    return clade_names

def get_final_subclades(clade_names, clade_descendants, sister_species_dict):
    """
    Creates a dictionary of final subclades, where keys are clade names and values are lists of species in each clade.
    Returns the dictionary of final subclades.
    """
    chosen_clades = defaultdict(list)
    for clade in tqdm(clade_names, desc="Creating final subclades"):
        descendant_sp = set()
        for descendant in clade_descendants[clade]:
            if descendant in leaf_names:
                cluster = find_cluster_from_species(descendant, sister_species_dict)
                if cluster:
                    descendant_sp.update(sister_species_dict[cluster])
        chosen_clades[clade] = list(descendant_sp)
    
    return chosen_clades

def closest_outgroup_leaf(tree, clade_name, leaf_names):
    """
    Return the name of the leaf (species) that is NOT under clade_name
    with the minimal branch distance to the clade's MRCA node.
    """
    clade_node = tree.search_nodes(name=clade_name)[0]
    clade_leaf_names = {leaf.name for leaf in clade_node.get_leaves()}
    outside_candidates = [ln for ln in leaf_names if ln not in clade_leaf_names]
    if not outside_candidates:
        return None
    # Distance from clade MRCA to each outside leaf
    best = min(outside_candidates, key=lambda ln: tree.get_distance(clade_node, tree.search_nodes(name=ln)[0]))
    return best


def add_outgroups_to_chosen_clades(tree, chosen_clades, leaf_names, min_size=3):
    """
    For each clade with >= min_size members, add the closest outgroup leaf (by MRCA->leaf distance).
    Returns (augmented_chosen_clades, outgroup_map) where outgroup_map is {clade_name: outgroup_leaf}.
    """
    outgroup_map = {}
    augmented = {}
    for clade, members in chosen_clades.items():
        augmented_members = list(members)
        if len(members) >= min_size:
            og = closest_outgroup_leaf(tree, clade, leaf_names)
            if og is not None:
                outgroup_map[clade] = og
                if og not in augmented_members:
                    augmented_members.append(og)
        augmented[clade] = augmented_members
    return augmented, outgroup_map

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Identify functional groups within the master tree.')
    parser.add_argument('--sisters', type=str, help='Path to the sister species TSV.')
    parser.add_argument('--backbone', type=str, help='Path to the master tree.')
    parser.add_argument('--reps', type=str, help='Path to the board members file.')
    parser.add_argument('--output-clades', type=str, help='Path to the output directory.')
    parser.add_argument('--output-tree', type=str, help='Path to the output tree.')
    parser.add_argument('--maximum', type=int, help='Maximum number of species per group.')
    parser.add_argument('--gene-trees', type=str, help='Path to the gene trees file.')
    parser.add_argument('--gene-names', type=str, help='Path to the gene names file (newline-delimited... same order as the gene trees file).')
    parser.add_argument('--genome-list', type=str, help='Path to the genome list file (newline-delimited).')
    parser.add_argument('--outgroups-map', type=str, help='Path to CSV mapping subclade to chosen outgroup leaf.')
    args = parser.parse_args()

    # Logging setup
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in the basic inputs
    logging.info("Reading in input files...")
    sister_species_dict = get_sister_species_dict(args.sisters)
    binary_matrix, all_species = make_matrix(args.gene_trees, args.gene_names, args.genome_list)
    reps_dict, true_reps = get_reps_dict(args.reps, binary_matrix, sister_species_dict, all_species)
    backbone_tree = ete3.Tree(args.backbone, format=1)

    # Prepare the tree by identifying and removing overly separated representatives
    logging.info("Preparing the tree...")
    backbone_tree, mrca_dict, leaf_names, clade_names, mrca_descendants = prepare_tree(backbone_tree, reps_dict, true_reps, sister_species_dict)

    # Remove MRCAs that are descendants of other MRCAs
    mrca_dict, mrca_descendants = remove_nested_mrcas(mrca_dict, mrca_descendants)

    # Identify the descendants of each clade
    clade_descendants = get_clade_descendants(backbone_tree, clade_names, mrca_descendants)

    # Remove clades that are descendants of other MRCAs
    clade_names, clade_descendants = remove_nested_clades(clade_names, clade_descendants, mrca_dict, mrca_descendants)
    #print(clade_descendants)

    # Create a dictionary of all clade counts
    #print(sister_species_dict)
    clade_species_counts = get_clade_counts(clade_names, clade_descendants, leaf_names, sister_species_dict)
    print(clade_species_counts)
    #print(clade_species_counts)

    # Delete clades that have more than the maximum number of species (args.maximum)
    clade_names = delete_clades_over_maximum(clade_names, clade_descendants, clade_species_counts, args.maximum)
    #print(clade_names)

    # Create a dictionary of clades and their descendants
    chosen_clades = get_final_subclades(clade_names, clade_descendants, sister_species_dict)
    #print(chosen_clades)

    # Add a single nearest outgroup leaf to any subclade with >=3 members
    chosen_clades, outgroup_map = add_outgroups_to_chosen_clades(backbone_tree, chosen_clades, leaf_names, min_size=3)

    # Write subclade->outgroup CSV if requested
    if args.outgroups_map:
        with open(args.outgroups_map, 'w') as f_og:
            f_og.write("subclade,outgroup\n")
            for clade, og in outgroup_map.items():
                f_og.write(f"{clade},{og}\n")

    # Export the clades to a CSV file
    with open(args.output_clades, 'w') as f:
        for clade in chosen_clades.keys():
            for species in chosen_clades[clade]:
                f.write(f"{clade},{species}\n")













































# #Get the MRCAs of the clusters in the tree.
# def get_mrcas(tree, clusters_to_check, sister_species_dict):
#     # Get the leaf names
#     leaf_names = [leaf.name for leaf in tree.get_leaves()]
#     # Search for 'GCA017484205' in the tree
    
#     # Get a list of all clade names
#     clade_names = []
#     for node in tree.traverse():
#         if not node.is_leaf():
#             clade_names.append(node.name)
    
#     # Loop through each reps cluster and identify the species in the cluster, in the tree
#     # For each cluster, identify the MRCA and save the MRCA clade to a dictionary
#     mrca_dict = defaultdict(list)
#     for cluster in tqdm(clusters_to_check.keys(), desc="Finding MRCA"):
#         # Get the species in the cluster
#         cluster_species = sister_species_dict[cluster]
#         # Get the leaves in the tree that are in the cluster
#         cluster_leaves = [leaf for leaf in leaf_names if leaf in cluster_species]
#         # Get the MRCA of the cluster leaves
#         if len(cluster_leaves) == 1:
#             # If there is only one leaf, use that leaf as the MRCA
#             mrca = tree.search_nodes(name=cluster_leaves[0])[0]
#         else:
#             # If there are multiple leaves, get the MRCA of the leaves
#             mrca = tree.get_common_ancestor(cluster_leaves)
#         # Save the MRCA clade to the dictionary
#         mrca_dict[cluster] = mrca.name
#     return mrca_dict, leaf_names, clade_names

# # Get the descendants of the MRCAs
# def get_descendants(tree, mrca_dict, leaf_names):
#     # Loop through each MRCA and identify its descendants
#     mrca_descendants = defaultdict(list)
#     for cluster in tqdm(mrca_dict.keys(), desc="Finding descendants"):
#         # Get the MRCA clade
#         mrca_clade = mrca_dict[cluster]
#         # Get the leaves in the tree that are in the MRCA clade
#         mrca_node = tree.search_nodes(name=mrca_clade)[0]
#         descendants = mrca_node.get_descendants()
#         descendants = [descendant.name for descendant in descendants]
#         # Save the descendants to the dictionary
#         mrca_descendants[cluster] = descendants
    
#     return mrca_descendants

# # Count all descendants of the MRCAs (including the sister species the reps represent)
# def get_descendant_counts(mrca_descendants, leaf_names, sister_species, sister_species_dict):
#     mrca_descendant_counts = defaultdict(int)
#     for cluster in tqdm(mrca_descendants.keys(), desc="Counting species"):
#         descendant_sp = set()
#         for descendant in mrca_descendants[cluster]:
#             if descendant in leaf_names:
#                 # Need to go from the species name to the cluster name
#                 descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
#                 descendant_sp.update(sister_species_dict[descendant_cluster])
#         mrca_descendant_counts[cluster] = len(descendant_sp)
#     return mrca_descendant_counts

# # Remove reps that are too far separated from the inter-similar rep in the tree
# def identify_and_remove_wom_reps(tree, reps_dict, mrca_descendant_counts, offending_mrcas, leaf_names):
#     worst_offending_mrca = max(offending_mrcas, key=lambda x: mrca_descendant_counts[x])
#     wom_reps = reps_dict[worst_offending_mrca][1], reps_dict[worst_offending_mrca][2]
#     wom_reps_leaves = []
#     for leaf in leaf_names:
#         if leaf in wom_reps:
#             wom_reps_leaves.append(leaf)
#     leaves_to_keep = [leaf for leaf in leaf_names if leaf not in wom_reps_leaves]
#     original_root_name = tree.get_root().name
#     tree.prune(leaves_to_keep)
#     tree.get_tree_root().name = original_root_name
#     return tree

# # Make sure the reps aren't too separated + do basic descendant counting + get leaf names
# def prepare_tree(tree, reps_dict, sister_species_dict, sister_species):
#     tree_prepared = False
#     first_turn = True
#     clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()}

#     while not tree_prepared:

#         if not first_turn:
#             mrca_descendant_counts = get_descendant_counts(mrca_descendants, leaf_names, sister_species, sister_species_dict)
#             offending_mrcas = [mrca for mrca in mrca_descendant_counts.keys() if mrca_descendant_counts[mrca] > args.maximum]
#             # Get the cluster names of the offending MRCAs
#             offending_clusters = [cluster for cluster in mrca_descendant_counts.keys() if mrca_descendant_counts[cluster] > args.maximum]
#             # Get the cluster with the highest number of descendants
#             #print(mrca_descendant_counts)

#             #print(f"Offending clusters: {offending_clusters}")
#             if len(offending_mrcas) == 0:
#                 tree_prepared = True
#                 # Save the tree to file (f"{args.output}_tree.nwk")
#                 tree.write(format=1, outfile=f"{args.output_tree}.nwk", format_root_node=True)
#                 clusters_to_check = {cluster: reps_dict[cluster] for cluster in reps_dict.keys()} # Reset to all the clusters for final clade count steps.
#             else:
#                 print(f"Identified {len(offending_mrcas)} clusters that are too separated.")
#                 tree = identify_and_remove_wom_reps(tree, reps_dict, mrca_descendant_counts, offending_mrcas, leaf_names)
#                 # Make clusters to check just the offending clusters, minus the worst offending cluster (which has been dealt with)
#                 worst_offending_cluster = max(offending_clusters, key=lambda x: mrca_descendant_counts[x])
#                 print(f"Removing {worst_offending_cluster} from the tree.")
#                 clusters_to_check = {cluster: reps_dict[cluster] for cluster in offending_clusters if cluster != worst_offending_cluster}
#         else:
#             first_turn = False

#         mrca_dict, leaf_names, clade_names = get_mrcas(tree, clusters_to_check, sister_species_dict)
#         mrca_descendants = get_descendants(tree, mrca_dict, leaf_names)

#     return tree, mrca_dict, leaf_names, clade_names, mrca_descendants

# if __name__ == '__main__':
#     parser = argparse.ArgumentParser(description='Identify functional groups within the master tree.')
#     parser.add_argument('--sisters', type=str, help='Path to the sister species TSV.')
#     parser.add_argument('--master', type=str, help='Path to the master tree.')
#     parser.add_argument('--reps', type=str, help='Path to the board members file.')
#     parser.add_argument('--output-clades', type=str, help='Path to the output directory.')
#     parser.add_argument('--output-tree', type=str, help='Path to the output tree.')
#     parser.add_argument('--maximum', type=int, help='Maximum number of species per group.')
#     args = parser.parse_args()

#     # Read in the sister species file
#     sister_species = pd.read_csv(args.sisters, header=None)
#     sister_species.columns = ['cluster', 'species']
#     # Convert to a dictionary
#     sister_species_dict = defaultdict(list)
#     for _, row in sister_species.iterrows():
#         sister_species_dict[row['cluster']].append(row['species'])
    
#     # Read in the reps file (In the format Cluster	Intra_Similar	Intra_Dissimilar	Inter_Similar) and convert to a dictionary
#     reps = pd.read_csv(args.reps, index_col=0)
#     reps_dict = defaultdict(list)
#     for _, row in reps.iterrows():
#         reps_dict[row.name].append(row['Intra_Similar'])
#         reps_dict[row.name].append(row['Intra_Dissimilar'])
#         reps_dict[row.name].append(row['Inter_Similar'])
    

#     ###################################################
#     ##### Crawl through the tree and identify functional groups #####
#     ###################################################
#     # Read the master file
#     master_tree = ete3.Tree(args.master, format=1)

#     # If the outgroup is specified, set it as the outgroup
#     if args.outgroup:
#         master_tree.write(format=1, outfile=f"{args.output_tree}.unrooted.nwk", format_root_node=True)
#         master_tree.set_outgroup(master_tree.search_nodes(name=args.outgroup)[0])
#     master_tree, mrca_dict, leaf_names, clade_names, mrca_descendants = prepare_tree(master_tree, reps_dict, sister_species_dict, sister_species)

#     # Remove MRCAs that are descendants of other MRCAs
#     to_remove = []
#     for cluster in tqdm(mrca_descendants.keys(), desc="Removing MRCAs"):
#         for cluster2 in mrca_descendants.keys():
#             if cluster != cluster2:
#                 if mrca_dict[cluster] in mrca_descendants[cluster2]:
#                     to_remove.append(cluster)
#                     break
#     for cluster in to_remove:
#         mrca_dict.pop(cluster)
#         mrca_descendants.pop(cluster)
    
#     # Identify all the descendants of each clade
#     clade_names = [clade for clade in clade_names if clade not in mrca_descendants.values()]
#     clade_descendants = defaultdict(list)
#     for clade in tqdm(clade_names, desc="Finding descendants"):
#         clade_node = master_tree.search_nodes(name=clade)[0]
#         descendants = clade_node.get_descendants()
#         descendants = [descendant.name for descendant in descendants]
#         clade_descendants[clade] = descendants
    
#     # Remove clades that are descendants of MRCAs
#     to_remove = []
#     for clade in tqdm(clade_descendants.keys(), desc="Removing clades"):
#         for cluster in mrca_dict.keys():
#             if clade != mrca_dict[cluster]:
#                 if clade in mrca_descendants[cluster]:
#                     to_remove.append(clade)
#     to_remove = list(set(to_remove))
#     for clade in to_remove:
#         clade_descendants.pop(clade)
#         clade_names.remove(clade)

#     # Create a dictionary of all clade counts (Essentially the same as above, but for all clades)
#     clade_species_counts = defaultdict(int)
#     for clade in tqdm(clade_names, desc="Counting species"):
#         descendant_sp = set()
#         for descendant in clade_descendants[clade]:
#             if descendant in leaf_names:
#                 # Need to go from the species name to the cluster name
#                 descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
#                 descendant_sp.update(sister_species_dict[descendant_cluster])
#         clade_species_counts[clade] = len(descendant_sp)

#     # Delete clades that have more than the maximum number of species
#     clade_names = [clade for clade in clade_names if clade_species_counts[clade] <= args.maximum]
#     # Select the most ancestral remaining clades
#     to_remove = []
#     for clade in tqdm(clade_names, desc="Removing clades"):
#         for clade2 in clade_names:
#             if clade != clade2:
#                 if clade in clade_descendants[clade2]:
#                     to_remove.append(clade)
#                     break
#     for clade in to_remove:
#         clade_names.remove(clade)

#     # Create a dictionary of the chosen clades, and all the descendant species of those clades (including those that are not in the tree)
#     chosen_clades = defaultdict(list)
#     for clade in tqdm(clade_names, desc="Creating clades"):
#         descendant_sp = set()
#         for descendant in clade_descendants[clade]:
#             if descendant in leaf_names:
#                 # Need to go from the species name to the cluster name
#                 descendant_cluster = sister_species[sister_species['species'] == descendant]['cluster'].values[0]
#                 descendant_sp.update(sister_species_dict[descendant_cluster])
#         chosen_clades[clade] = list(descendant_sp)
#     print(chosen_clades)
    
#     # Write the clades to a file
#     with open(os.path.join(f"{args.output_clades}"), 'w') as clades_file:
#         for clade in chosen_clades.keys():
#             for species in chosen_clades[clade]:
#                 clades_file.write(f"{clade},{species}\n")
