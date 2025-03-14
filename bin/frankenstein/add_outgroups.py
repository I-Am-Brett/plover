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

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Add outgroups to the gene presence/absence matrix.')
    parser.add_argument('--matrix', type=str, help='Path to the gene presence/absence matrix (CSV).')
    parser.add_argument('--clusters', type=str, help='Path to the clusters file (CSV).')
    parser.add_argument('--output-outgroups', type=str, help='Path to the output directory.')
    parser.add_argument('--output-clusters', type=str, help='Path to the output directory.')
    args = parser.parse_args()

    # Read in the gene presence/absence matrix
    matrix = pd.read_csv(args.matrix, index_col=0)

    # Read in the clusters
    clusters = pd.read_csv(args.clusters)

    # Create a dictionary of clusters
    cluster_dict = defaultdict(list)
    for _, rows in clusters.iterrows():
        cluster_dict[rows['Cluster']].append(rows['Genome'])

    # If there is 3 or fewer clusters total, then we just need to make them all singletons and make an empty outgroups file (with the header "Cluster,Outgroup")
    if len(cluster_dict.keys()) <= 3:
        with open(os.path.join(args.output_clusters), 'w') as f:
            f.write("Cluster,Genome\n")
            for cluster, genomes in cluster_dict.items():
                for genome in genomes:
                    f.write(f"singleton,{genome}\n")
        with open(os.path.join(args.output_outgroups), 'w') as f:
            f.write("Cluster,Outgroup\n")
        exit()
            
    
    # Create a counter of the number of genomes in each cluster
    cluster_counter = Counter(clusters['Cluster'])

    # Create a list of clusters that need to have outgroups added (i.e. clusters with three or more genomes)
    clusters_to_add_outgroups = [cluster for cluster, count in cluster_counter.items() if count >= 3]

    # Delete columns in the matrix where the column header (which are genome IDs) does not appear in the clusters file
    matrix = matrix.loc[:, matrix.columns.isin(clusters['Genome'])]

    # Loop through the clusters_to_add_outgroups, and identify which species (outside of the cluster) share the most gene families with species in the cluster. Select only one (the most shared gene families / if there is a tie, select the first one alphabetically) to be the outgroup.
    # Add these to an outgroups dictionary (key = cluster, value = chosen outgroup)
    # Loop through clusters that need outgroups and find the best outgroup
    outgroups = {}
    all_species = set(matrix.columns)

    for cluster in clusters_to_add_outgroups:
        cluster_species = set(cluster_dict[cluster])  # Species inside the cluster

        # Find species **outside** the cluster (potential outgroups)
        non_cluster_species = list(all_species - cluster_species)

        # Step 1: Find genes present in **any** species inside the cluster
        cluster_gene_mask = matrix[list(cluster_species)].any(axis=1)  # Boolean mask for genes present in cluster

        # Step 2: Compute shared genes count for all non-cluster species at once
        shared_counts = matrix.loc[cluster_gene_mask, non_cluster_species].sum(axis=0)

        # Step 3: Select the best outgroup (highest shared count, alphabetical tie-breaker)
        best_outgroup = shared_counts.idxmax()

        # Store results
        outgroups[cluster] = best_outgroup

    # Export updated clusters file and a dedicated outgroups file
    with open(os.path.join(args.output_clusters), 'w') as f:
        f.write("Cluster,Genome\n")
        for cluster in clusters_to_add_outgroups:
            outgroup = outgroups[cluster]
            cluster_dict[cluster].append(outgroup)
            for genome in cluster_dict[cluster]:
                f.write(f"{cluster},{genome}\n")
        # Add clusters with two or less genomes. For the cluster ID, we will make them all equal "singleton"
        for cluster, genomes in cluster_dict.items():
            if len(genomes) == 2:
                for genome in genomes:
                    f.write(f"{cluster},{genome}\n")
            if len(genomes) == 1:
                f.write(f"singleton,{genomes[0]}\n")
    with open(os.path.join(args.output_outgroups), 'w') as f:
        f.write("Cluster,Outgroup\n")
        for cluster, outgroup in outgroups.items():
            f.write(f"{cluster},{outgroup}\n")
        