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
import csv


def make_jaccard_distances(matrix, threads):
    # Convert the matrix from boolean to integer
    logging.info("Formatting the matrix...")
    matrix = matrix.to_numpy()
    matrix = matrix.astype(bool)
    matrix_array = matrix.T

    # Computing the binary matrix
    logging.info("Computing the Jaccard matrix...")
    distances = pairwise_distances(matrix_array, metric='jaccard', n_jobs=threads)
    sqr_distances = ssd.squareform(distances, checks=False)
    linkage = sch.linkage(sqr_distances, method='complete')

    return distances, linkage


# Extract the clusters from the linkage matrix using a given threshold
def extract_clusters(linkage, threshold, nucleotides):
    clusters = sch.fcluster(linkage, threshold, criterion='distance')
    cluster_dict = defaultdict(list)
    for species, cluster in zip(nucleotides, clusters):
        cluster_dict[cluster].append(species)
    return cluster_dict


def loop_over_thresholds(linkage, threshold, threshold_clusters, nucleotides):
    # Initialize tqdm progress bar
    threshold = 1
    total_steps = int(threshold / 0.001) + 1
    with tqdm(total=total_steps, desc="Processing thresholds", unit=" iterations") as pbar:
        while threshold >= 0:
            # Extract clusters for the current threshold
            cluster_dict = extract_clusters(linkage, threshold, nucleotides)
            
            # Get the cluster sizes
            cluster_sizes = [len(members) for members in cluster_dict.values()]
            counter = Counter(cluster_sizes)
            total_clusters = len(cluster_dict)
            clusters_with_1 = counter[1]
            clusters_with_2 = counter[2]
            clusters_with_3 = counter[3]
            clusters_with_4_or_more = sum(1 for size in cluster_sizes if size >= 4)
            expectation = (clusters_with_1 +
                (2 * clusters_with_2) +
                (3 * clusters_with_3) +
                (3 * clusters_with_4_or_more))
            max_species_in_cluster = max(cluster_sizes) if cluster_sizes else 0

            # Append the cluster information to the dataframe using pd.concat
            new_row = pd.DataFrame([{'Threshold': threshold,
                'Total Clusters': total_clusters,
                'Clusters with 1 Species': clusters_with_1,
                'Clusters with 2 Species': clusters_with_2,
                'Clusters with 3 Species': clusters_with_3,
                'Clusters with 4 or more Species': clusters_with_4_or_more,
                'Expected Species in Rep Tree': expectation,
                'Max Species in a Cluster': max_species_in_cluster}])
            threshold_clusters = pd.concat([threshold_clusters, new_row], ignore_index=True)
            
            # Decrease the threshold by 0.001
            threshold = round(threshold - 0.001, 3)
            pbar.update(1)  # Update the progress bar
    
    return threshold_clusters


def analyse_thresholds(threshold_clusters, output_clusters):
        # In the threshold_clusters dataframe, disregard any rows with...
        # Expected species in rep tree > 1,500
        # Max species in a cluster > 1,200
        threshold_clusters = threshold_clusters[(threshold_clusters['Expected Species in Rep Tree'] <= 1500) & (threshold_clusters['Max Species in a Cluster'] <= 1200)]

        # Check if the dataframe is empty
        if threshold_clusters.empty:
            logging.info("\n\n\nThere are ZERO thresholds that make clusters with 1,500 or fewer species in the rep tree and 1,200 or fewer species in a single cluster.")
            exit(1)
        
        # Find the optimal threshold (the lowest threshold left)
        optimal_threshold = threshold_clusters['Threshold'].min()
        logging.info(f"The optimal threshold is {optimal_threshold}.")

        # Extract the clusters for the optimal threshold
        final_clusters = extract_clusters(linkage, optimal_threshold, nucleotides)
        logging.info(f"Extracted {len(final_clusters)} clusters for the optimal threshold.")

        # Write the clusters to a file (one cluster per line, cluster ID is column 1, species ID is column 2)
        with open(output_clusters, 'w') as f:
            for cluster in final_clusters.keys():
                for species in final_clusters[cluster]:
                    f.write(f'{cluster},{species}\n')
        
        return final_clusters


def generate_clusters(linkage, threshold, nucleotides, output_clusters, output_thresholds):
    # Prepare the threshold_clusters dataframe to track optimal threshold to use
    threshold_clusters = pd.DataFrame(columns=['Threshold', 'Total Clusters', 'Clusters with 1 Species', 'Clusters with 2 Species', 'Clusters with 3 Species', 'Clusters with 4 or more Species', 'Expected Species in Rep Tree', 'Max Species in a Cluster'])
    
    # Loop through the thresholds and find optimal thresholds
    threshold_clusters = loop_over_thresholds(linkage, threshold, threshold_clusters, nucleotides)

    # Write the threshold_clusters dataframe to a file
    threshold_clusters.to_csv(output_thresholds, index=False)

    # Analyse the threshold_clusters dataframe to find the optimal threshold, and extract the clusters
    final_clusters = analyse_thresholds(threshold_clusters, output_clusters)

    return final_clusters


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
    parser.add_argument('--output-clusters', type=str, help='Path to the cluster output file.')
    parser.add_argument('--output-thresholds', type=str, help='Path to the threshold analysis output file.')
    parser.add_argument('--jaccard', type=str, help='Path to the Jaccard distance matrix.')
    parser.add_argument('--reps', type=str, help='Path to the reps output file.')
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

    # Concatenate all chunks into a single DataFrame
    logging.info("Concatenating the data chunks...")
    matrix = pd.concat(data_chunks)

    # Make the Jaccard distances matrix + linkage tree
    distances, linkage = make_jaccard_distances(matrix, args.threads)

    logging.info("Extracting clusters...")
    # Get the clusters
    cluster_dict = generate_clusters(linkage, args.threshold, nucleotides, args.output_clusters, args.output_thresholds)

    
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