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
from collections import defaultdict, Counter
import scipy.cluster.hierarchy as sch
import scipy.spatial.distance as ssd
from tqdm import tqdm
import re
import logging
import datetime
from sklearn.metrics import pairwise_distances
from scipy.sparse import csc_matrix

# def jaccard_distance_binary(X):
#     n = X.shape[0]
#     D = np.zeros((n, n), dtype=np.float32)
#     for i in tqdm(range(n), desc="Calculating Jaccard Distances", unit=" species"):
#         A = X[i]
#         rest = X[i+1:]

#         intersection = np.logical_and(A, rest).sum(axis=1)
#         union = np.logical_or(A, rest).sum(axis=1)

#         dist = 1.0 - (intersection / np.where(union == 0, 1, union))
#         D[i, i+1:] = dist
#         D[i+1:, i] = dist
#     return D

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
    parser.add_argument('--threads', type=int, help='Number of threads to use.')
    args = parser.parse_args()

    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in the genome list
    logging.info("Reading in the genome list...")
    nucleotides = []
    with open(args.genomes, 'r') as f:
        for line in f:
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = genome_id.split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides.append(genome_id)

    # Read the gene presence/absence matrix, it already has the species in alphabetical order (columns) and genes (rows)
    logging.info("Reading in the gene presence/absence matrix in chunks of 5000...")
    # Define the chunk size for reading the file
    chunk_size = 5000  # Adjust this based on your file size and memory constraints

    # Initialize an empty DataFrame to store the data
    data_chunks = []

    # Open the file and read it in chunks
    with pd.read_csv(args.matrix, index_col=0, chunksize=chunk_size, low_memory=False) as f:
        for chunk in tqdm(f, desc="Loading CSV", unit=" chunks"):
            data_chunks.append(chunk)
    # with tqdm(total=None, desc="Loading CSV ", unit="rows") as pbar:
    #     for chunk in pd.read_csv(args.matrix, index_col=0, chunksize=chunk_size):
    #         data_chunks.append(chunk)
    #         pbar.update(len(chunk))

    # Concatenate all chunks into a single DataFrame
    logging.info("Concatenating the data chunks...")
    matrix = pd.concat(data_chunks)
    #matrix = pd.read_csv(args.matrix, index_col=0)
    # Convert the matrix from boolean to integer
    matrix = matrix.to_numpy()
    matrix = matrix.astype(bool)
    matrix_array = matrix.T

    # Computing the binary matrix
    logging.info("Computing the binary matrix...")
    distances = pairwise_distances(matrix_array, metric='jaccard', n_jobs=args.threads)
    logging.info("Converting to squareform...")
    sqr_distances = ssd.squareform(distances, checks=False)
    logging.info("Performing single linkage clustering...")
    linkage = sch.linkage(sqr_distances, method='complete')
    logging.info("Extracting clusters...")


    final_clusters = {}
    previous_clusters = {}
    threshold = 1
    cluster_id_counter = 0
    keep_clustering = True
    random_counter = 0

    while threshold >= 0:
        print(f"Current threshold: {threshold}")
        clusters = sch.fcluster(linkage, threshold, criterion='distance')
        cluster_dict = defaultdict(list)
        for species, cluster in zip(nucleotides, clusters):
            cluster_dict[cluster].append(species)
        
        threshold_to_nearest_hundredth = int(threshold * 100)
        specific_output = os.path.join(args.output + f'_clusters_{int(threshold_to_nearest_hundredth)}.csv')
        with open(specific_output, 'w') as f:
            for cluster, species in cluster_dict.items():
                f.write(f'{cluster},{species}\n')
        threshold -= 0.01
    exit(1)

    # while keep_clustering:
    #     # Step 1: Assign temporary clusters at current threshold
    #     temp_assignments = sch.fcluster(linkage, threshold, criterion='distance')
    #     temp_clusters = {sp: cl for sp, cl in zip(nucleotides, temp_assignments) if sp not in final_clusters}

    #     # Step 2: Count species per cluster
    #     cluster_counts = Counter(temp_clusters.values())

    #     # Step 3: Track stragglers and group them by previous cluster ID (ints only)
    #     straggler_groups = defaultdict(list)
    #     for sp, cl in temp_clusters.items():
    #         if cluster_counts[cl] < 4:
    #             if threshold >= 0.53:
    #                 straggler_groups[random_counter].append(sp)
    #                 random_counter += 1
    #             else:
    #                 prev_cl = previous_clusters.get(sp)
    #                 straggler_groups[prev_cl].append(sp)

    #     for group in straggler_groups.values():
    #         for sp in group:
    #             final_clusters[sp] = cluster_id_counter
    #         cluster_id_counter += 1

    #     # Step 4: Finalize mid-size clusters
    #     for cl, count in cluster_counts.items():
    #         if 4 <= count <= 400:
    #             cluster_members = [sp for sp, cluster in temp_clusters.items() if cluster == cl]
    #             for sp in cluster_members:
    #                 final_clusters[sp] = cluster_id_counter
    #             cluster_id_counter += 1

    #     # Step 5: Identify large clusters for next round
    #     large_clusters = [cl for cl, count in cluster_counts.items() if count > 400]
    #     if not large_clusters or threshold <= 0:
    #         # Finalize any remaining unassigned species
    #         for sp, cl in temp_clusters.items():
    #             if sp not in final_clusters:
    #                 final_clusters[sp] = cluster_id_counter
    #         keep_clustering = False
    #     else:
    #         # Save current cluster assignments for straggler ancestry
    #         previous_clusters = temp_clusters.copy()
    #         threshold -= 0.05
    #     logging.info(f"Current threshold: {int(threshold)}, finalised clusters: \n {final_clusters} \n")

    # # Build reverse mapping: cluster_id -> list of species
    # cluster_dict = defaultdict(list)
    # for species, cluster in final_clusters.items():
    #     cluster_dict[cluster].append(species)

    # Write the clusters to a file (one cluster per line, cluster ID is column 1, species ID is column 2)
    logging.info("Writing the clusters to file...")
    with open(os.path.join(args.output), 'w') as f:
        for cluster in cluster_dict.keys():
            for species in cluster_dict[cluster]:
                f.write(f'{cluster},{species}\n')
    
    # Save the Jaccard distance matrix
    #jaccard_matrix = pd.DataFrame(ssd.squareform(distances), index=nucleotides, columns=nucleotides)
    jaccard_matrix = pd.DataFrame(distances, index=nucleotides, columns=nucleotides)
    #jaccard_matrix.to_csv(args.jaccard)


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

    # #1. Convert the clusters object to a dictionary
    # cluster_dict = defaultdict(list)
    # for cluster, species in zip(clusters, nucleotides):
    #     cluster_dict[cluster].append(species)
    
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