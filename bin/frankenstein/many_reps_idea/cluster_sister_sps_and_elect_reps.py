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
import scipy.cluster.hierarchy as sch
import scipy.spatial.distance as ssd
from tqdm import tqdm
import re

# Identify the species that is most similar to the other species in the cluster
def find_most_intra_similar(cluster, jaccard, current_cluster):
    min_avg_distance = float('inf')
    most_intra_similar = None

    for species in current_cluster:
        distances = [jaccard.loc[species, other] for other in current_cluster if other != species]
        avg_distance = sum(distances) / len(distances)
        if avg_distance < min_avg_distance:
            min_avg_distance = avg_distance
            most_intra_similar = species

    return most_intra_similar

# Identify the species that is most dissimilar to the other species in the cluster
def find_most_intra_dissimilar(cluster, jaccard, current_cluster, most_intra_similar):
    max_avg_distance = -1
    most_intra_dissimilar = None

    for species in current_cluster:
        if species == most_intra_similar:
            continue
        distances = [jaccard.loc[species, other] for other in current_cluster if other != species]
        avg_distance = sum(distances) / len(distances)
        if avg_distance > max_avg_distance:
            max_avg_distance = avg_distance
            most_intra_dissimilar = species
    return most_intra_dissimilar

def find_most_inter_similar(cluster, jaccard, current_cluster, most_intra_similar, most_intra_dissimilar):
    min_avg_inter_distance = float('inf')
    most_inter_similar = None

    all_other_species = []
    for species_list in cluster_dict.values():
        if species_list != current_cluster:
            all_other_species.extend(species_list)

    for species in current_cluster:
        if species in [most_intra_similar, most_intra_dissimilar]:
            continue
        distances = [jaccard.loc[species, other] for other in all_other_species]
        avg_distance = sum(distances) / len(distances)
        if avg_distance < min_avg_inter_distance:
            min_avg_inter_distance = avg_distance
            most_inter_similar = species
    return most_inter_similar

def elect_representatives(cluster_dict, jaccard_matrix, current_cluster):
    # For each cluster, find the three species that best fit the following categories:
    # 1. The species that is most similar to the other species in the cluster
    # 2. The species that is most dissimilar to the other species in the cluster
    # 3. The species that is most similar to the species in the other clusters
    # Find the species that is most similar to the other species in the cluster
    most_intra_similar = find_most_intra_similar(cluster, jaccard_matrix, current_cluster)
    
    # Find the species that is most dissimilar to the other species in the cluster
    most_intra_dissimilar = find_most_intra_dissimilar(cluster, jaccard_matrix, current_cluster, most_intra_similar)

    # Find the species that is most similar to the species in the other clusters
    most_inter_similar = find_most_inter_similar(cluster, jaccard_matrix, current_cluster, most_intra_similar, most_intra_dissimilar)

    return most_intra_similar, most_intra_dissimilar, most_inter_similar

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Cluster closely related species (sister species) based on MASH distances.')
    parser.add_argument('--matrix', type=str, help='Path to the Original Gene Presence/Absence Binary Matrix.')
    parser.add_argument('--genomes', type=str, help='Path to the genome list (newline-separated).')
    parser.add_argument('--threshold', type=float, help='MASH distance threshold for sister species.')
    parser.add_argument('--output', type=str, help='Path to the output folder.')
    parser.add_argument('--jaccard', type=str, help='Path to the Jaccard distance matrix.')
    parser.add_argument('--reps', type=str, help='Path to the board members file.')
    parser.add_argument('--master-tree', type=str, help='Path to the master tree file.')
    args = parser.parse_args()

    # Read in the genome list
    nucleotides = []
    with open(args.genomes, 'r') as f:
        for line in f:
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = genome_id.split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides.append(genome_id)

    # Read the gene presence/absence matrix, it already has the species in alphabetical order (columns) and genes (rows)
    matrix = pd.read_csv(args.matrix, index_col=0)
    matrix = matrix.loc[:, nucleotides]
    # Convert the matrix from boolean to integer
    matrix = matrix.astype(int)

    # Perform single linkage clustering based on the Jaccard distance
    # Any two species with a Jaccard distance less than the threshold are considered sister species
    distances = ssd.pdist(matrix.T, 'jaccard')
    linkage = sch.linkage(distances, method='single')
    clusters = sch.fcluster(linkage, args.threshold, criterion='distance')

    # Write the clusters to a file (one cluster per line, cluster ID is column 1, species ID is column 2)
    with open(os.path.join(args.output), 'w') as f:
        for cluster, species in zip(clusters, nucleotides):
            f.write(f'{cluster},{species}\n')
    
    # Save the Jaccard distance matrix
    jaccard_matrix = pd.DataFrame(ssd.squareform(distances), index=nucleotides, columns=nucleotides)
    jaccard_matrix.to_csv(args.jaccard)


    # Now, for each cluster (with 4 or more species), we need to identify the three following species:
    # 1. The species that is most similar to the other species in the cluster
    # 2. The species that is most dissimilar to the other species in the cluster
    # 3. The species that is most similar to the species in the other clusters
    # It is likely that there will be some overlap between these species, but we want to identify the species that best fits each category, beginning with the first category.
    # Once a species is assigned to a category, it cannot be assigned to another category.
    # The output will be a tab-separated file with the following columns:
    # 1. Cluster ID, 2. Intra_Similar, 3. Intra_Dissimilar, 4. Inter_Similar
    # The output file will be written to the same directory as the cluster file.
    # The output file will be named 'sister_species_board_members.tsv'

    #1. Convert the clusters object to a dictionary
    cluster_dict = defaultdict(list)
    for cluster, species in zip(clusters, nucleotides):
        cluster_dict[cluster].append(species)
    
    #2. Disregard clusters with less than 4 species
    trimmed_cluster_dict = {k:v for k,v in cluster_dict.items() if len(v) >= 4}

    #3. Create a dictionary to store the board members
    board_members = {}

    #4. For each cluster, elect the board members
    for cluster, species in tqdm(trimmed_cluster_dict.items()):
        most_intra_similar, most_intra_dissimilar, most_inter_similar = elect_representatives(trimmed_cluster_dict, jaccard_matrix, species)
        board_members[cluster] = [most_intra_similar, most_intra_dissimilar, most_inter_similar]

    #5. Write the board members to a file
    with open(args.reps, 'w') as f:
        f.write('Cluster,Intra_Similar,Intra_Dissimilar,Inter_Similar\n')
        for cluster, members in board_members.items():
            f.write(f'{cluster},{members[0]},{members[1]},{members[2]}\n')
    
    # Now, create a .txt list (newline-separated) of the following species: all the board members, and all the species in clusters with 3 or fewer species
    # This is the master tree file
    master_tree_species = []
    for cluster, species in cluster_dict.items():
        if len(species) <= 3:
            master_tree_species.extend(species)
    for members in board_members.values():
        master_tree_species.extend(members)
    with open(args.master_tree, 'w') as f:
        for species in master_tree_species:
            f.write(f'{species}\n')