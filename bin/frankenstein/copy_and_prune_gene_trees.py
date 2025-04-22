#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
import ete3
import copy
from tqdm import tqdm

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Add outgroups to the gene presence/absence matrix.')
    parser.add_argument('--matrix', type=str, help='Path to the gene presence/absence matrix (CSV).')
    parser.add_argument('--clusters', type=str, help='Path to the clusters file (CSV).')
    parser.add_argument('--genes', type=str, help='Path to the gene trees.')
    parser.add_argument('--outgroups', type=str, help='Path to the outgroups file.')
    parser.add_argument('--output', type=str, help='Path to the output directory.')
    args = parser.parse_args()

    # Read in the gene presence/absence matrix
    matrix = pd.read_csv(args.matrix, index_col=0)

    # Read in the clusters
    clusters = pd.read_csv(args.clusters)

    # Create a dictionary of clusters
    cluster_dict = defaultdict(list)
    for _, rows in clusters.iterrows():
        cluster_dict[str(rows['Cluster'])].append(rows['Genome'])
    
    # Deal with the "singletons" (clusters with three or fewer genomes) at the end. The cluster ID is "singleton"
    singletons = clusters[clusters['Cluster'] == 'singleton']
    without_singletons = [cluster for cluster in cluster_dict.keys() if cluster != 'singleton' and len(cluster_dict[cluster]) > 2]

    # Loop through each cluster and identify what species are present using the clusters dict.
    # Determine which gene trees have 4 or more species in that cluster using the matrix.
    # Open the gene tree file and prune out any species that aren't the "cluster" species... (The leaf names are in the format "{Genome ID}_{Gene ID}" so need to split on the underscore)
    # Do a check that there are at least 4 species in the tree after pruning and note the species.
    # Write the pruned tree to the path "{output}/pruned_trees/{cluster}/{gene_tree}.pruned"
    # Append "gene tree xyz used with abc species" to a log file "{output}/logs/{cluster}.txt"

    # Create the output directories
    os.makedirs(args.output, exist_ok=True)
    pruned_trees_dir = os.path.join(args.output, 'pruned_trees')
    os.makedirs(pruned_trees_dir, exist_ok=True)
    logs_dir = os.path.join(args.output, 'logs')
    os.makedirs(logs_dir, exist_ok=True)

    # Pre-load all gene trees
    all_gene_tree_paths = [gene for gene in os.listdir(args.genes) if gene.endswith(".faa.contree")]
    all_gene_tree_objects = {os.path.splitext(os.path.splitext(gene)[0])[0]: ete3.Tree(os.path.join(args.genes, gene), format=1) for gene in tqdm(all_gene_tree_paths, desc="Pre-loading gene trees")}
    all_gene_tree_species_names = {}
    for gene_tree in tqdm(all_gene_tree_objects.keys(), desc="Pre-learning gene tree leaf names"):
        gene_tree_species = [leaf for leaf in all_gene_tree_objects[gene_tree].get_leaf_names()]
        all_gene_tree_species_names[gene_tree] = gene_tree_species

    # Loop through each cluster
    for cluster in tqdm(without_singletons, desc="Processing sister species clusters"):

        os.makedirs(os.path.join(pruned_trees_dir, str(cluster)), exist_ok=True)

        # Determine the species in the cluster
        cluster_species = set(cluster_dict[cluster])

        # Create copy of the matrix with only the cluster species and get the genes to use
        matrix_copy = matrix.copy()
        matrix_copy = matrix_copy.loc[:, matrix_copy.columns.isin(cluster_species)]
        genes_to_use = matrix_copy.index[matrix_copy.any(axis=1)].tolist()

        # Loop through each gene tree that is used by the cluster
        for gene in genes_to_use:
            if str(gene) in all_gene_tree_objects.keys():
                active_tree = all_gene_tree_objects[str(gene)].copy()
                active_tree_species_to_keep = [active_tree_leaf for active_tree_leaf in all_gene_tree_species_names[str(gene)] if active_tree_leaf.split('_')[0] in cluster_species]

                if len(active_tree_species_to_keep) >3:
                    active_tree.prune(active_tree_species_to_keep)
                    active_tree.write(outfile=os.path.join(pruned_trees_dir, str(cluster), f"{gene}.pruned"))

                    with open(os.path.join(logs_dir, f"{cluster}.txt"), 'a') as log_file:
                        log_file.write(f"Gene tree {gene} used with {len(active_tree_species_to_keep)} species\n")
    
    # Open the outgroups file
    outgroups = pd.read_csv(args.outgroups)
    # Loop through the outgroups file. Col1 is the cluster, col2 is the outgroup species. Delete the outgroup species from the cluster_dict cluster.
    for _, row in outgroups.iterrows():
        cluster_dict[str(row['Cluster'])].remove(row['Outgroup'])

    # Create a dictionary where key is the species name, and value is either the cluster name for that species if it is NOT in the singletons, or the species name if it is in the singletons
    species_to_cluster = {}
    all_species = set([species for cluster in cluster_dict.keys() for species in cluster_dict[cluster]])
    for species in all_species:
        if species in singletons['Genome'].values:
            species_to_cluster[species] = species
        else:
            for cluster in cluster_dict.keys():
                if species in cluster_dict[cluster]:
                    species_to_cluster[species] = f"Cluster{cluster}"
                    break

    # Loop through all the gene trees and do the following
    # 1. Validate that at least one of the listed species is in the gene tree before proceeding, otherwise skip
    # 2. Prune the gene tree to only include the listed species
    # 2b. If there are fewer than 4 species in the pruned tree, skip
    # 3. Rename every species in the tree to the species_to_cluster dictionary value
    # 3b Keep a counter starting from 0. The species are in the format "{Genome ID}_{Gene ID}" so split on the underscore and use the first part to get the genome ID, to get the name to rename to. However, after renaming, add back in the underscore and set the value to the counter. Increment the counter.
    # 4. Write the pruned tree to the path "{output}/pruned_trees/master/{gene_tree}.pruned"
    # 5. Append "gene tree xyz used with abc species" to a log file "{output}/logs/master.txt"

    # Loop through each gene tree
    counter = 0
    os.makedirs(os.path.join(pruned_trees_dir, 'master'), exist_ok=True)
    for gene in tqdm(all_gene_tree_objects.keys(), desc="Processing singleton species clusters"):
        active_tree = all_gene_tree_objects[gene].copy()
        active_tree_species_to_keep = [active_tree_leaf for active_tree_leaf in all_gene_tree_species_names[gene] if active_tree_leaf.split('_')[0] in all_species]

        if len(active_tree_species_to_keep) > 3:
            active_tree.prune(active_tree_species_to_keep)

            # Rename the species
            for node in active_tree.traverse():
                if node.is_leaf():
                    genome_id = node.name.split('_')[0]
                    node.name = f"{species_to_cluster[genome_id]}_{counter}"
                    counter += 1

            active_tree.write(outfile=os.path.join(pruned_trees_dir, 'master', f"{gene}.pruned"))

            with open(os.path.join(logs_dir, 'master.txt'), 'a') as log_file:
                log_file.write(f"Gene tree {gene} used with {len(active_tree_species_to_keep)} species\n")


    # Create the families file.
    os.makedirs(os.path.join(args.output, 'families'), exist_ok=True)
    # Identify every folder in the pruned_trees directory
    pruned_tree_folders = [folder for folder in os.listdir(pruned_trees_dir) if os.path.isdir(os.path.join(pruned_trees_dir, folder))]
    # Loop through each folder
    for folder in pruned_tree_folders:
        gene_trees = [os.path.join(pruned_trees_dir, folder, gene) for gene in os.listdir(os.path.join(pruned_trees_dir, folder)) if gene.endswith(".pruned")]
        if len(gene_trees) > 0:
            # Open the families file for writing
            with open(os.path.join(args.output, 'families', f"families_{folder}.txt"), 'w') as fam_file:
                fam_file.write(f"[FAMILIES]\n")
                # Loop through each gene tree
                for i, gene in enumerate(gene_trees):
                    fam_file.write(f"- family_{i}\n")
                    fam_file.write(f"starting_gene_tree = {gene}\n")