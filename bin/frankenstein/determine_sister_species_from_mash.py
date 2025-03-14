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

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Cluster closely related species (sister species) based on MASH distances.')
    parser.add_argument('--mash', type=str, help='Path to the MASH distance table (TSV).')
    parser.add_argument('--genomes', type=str, help='Path to the genome list (newline-separated).')
    parser.add_argument('--threshold', type=float, help='MASH distance threshold for sister species.')
    parser.add_argument('--output', type=str, help='Path to the output folder.')
    args = parser.parse_args()

    # Read in the genome list
    nucleotides = []
    with open(args.genomes, 'r') as f:
        for line in tqdm(f, desc='Reading genomes list', total=sum(1 for line in open(args.genomes))):
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = genome_id.split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides.append(genome_id)

    print("Reading in the MASH distance table...")
    # Check if the MASH distance table file is empty
    if os.stat(args.mash).st_size == 0:
        # Add all genomes to their own cluster's
        with open(args.output, 'w') as f:
            f.write('Cluster,Genome\n')
            for i, genome in enumerate(nucleotides):
                genome_basename = os.path.splitext(os.path.basename(genome))[0]
                f.write(f'{i},{genome_basename}\n')
        print(f"Clusters written to {args.output}")
        exit()

    # Read in the MASH distance table, there are no headers
    mash = pd.read_csv(args.mash, sep='\t', header=None)
    
    # The columns are seq1, seq2, distance, P-value, and shared-hashes
    # Remove columns P-value and shared-hashes
    mash = mash.drop(columns=[3, 4])

    # Remove rows where seq1 == seq2 and/or distance > threshold
    mash = mash[(mash[0] != mash[1]) & (mash[2] >= args.threshold)]
    # Change columns 1 and 2 from file paths to genome IDs (basename without special characters + without extension)
    mash.loc[:, 0] = mash[0].apply(lambda x: os.path.basename(x))
    mash.loc[:, 1] = mash[1].apply(lambda x: os.path.basename(x))
    mash.loc[:, 0] = mash[0].apply(lambda x: x.split('.')[0])
    mash.loc[:, 1] = mash[1].apply(lambda x: x.split('.')[0])
    mash.loc[:, 0] = mash[0].apply(lambda x: re.sub(r'\W|_', '', x))
    mash.loc[:, 1] = mash[1].apply(lambda x: re.sub(r'\W|_', '', x))


    # Perform clustering on the MASH distance table.
    # Importantly, some of the nucleotides may not be in the MASH distance table, but we still want to assign them to their own cluster.
    # The other thing, is we NEED to make sure that the clusters overlap in species. We only want some very minimal overlap, but this is essential to ensure that we can combine the clusters later.

    # Create a square-form distance matrix
    print("Creating distance matrix...")
    genome_set = set(nucleotides)
    genome_list = sorted(genome_set)  # Sorted to ensure consistency
    genome_index = {genome: i for i, genome in enumerate(genome_list)}

    # Initialize a full distance matrix with NaNs
    dist_matrix = np.full((len(genome_list), len(genome_list)), np.nan)

    # Fill in known distances from MASH table
    for _, row in mash.iterrows():
        g1, g2, dist = row[0], row[1], row[2]
        if g1 in genome_set and g2 in genome_set:
            i, j = genome_index[g1], genome_index[g2]
            dist_matrix[i, j] = dist
            dist_matrix[j, i] = dist  # Ensure symmetry
    
    # Convert from ANI (out of 100, higher is more similar) to distance (0 is identical, higher is more different)
    dist_matrix = 1 - (dist_matrix / 100)

    # Replace NaNs with a large distance (effectively treating them as unlinked)
    np.fill_diagonal(dist_matrix, 0)  # Self-distances are 0
    dist_matrix = np.nan_to_num(dist_matrix, nan=1.0)  # Large value (1.0 means no similarity)

    print("Beginning hierarchical clustering...")
    # Convert to condensed form for hierarchical clustering
    condensed_dist_matrix = ssd.squareform(dist_matrix)

    # Perform hierarchical clustering using single-linkage to maximize connectivity
    linkage_matrix = sch.linkage(condensed_dist_matrix, method='ward')

    # Save the linkage matrix as a newick tree
    def linkage_to_newick(linkage_matrix, labels):
        def build_newick(node, newick, parent_dist, leaf_names):
            if node.is_leaf():
                return "%s:%.6f%s" % (leaf_names[node.id], parent_dist - node.dist, newick)
            else:
                left_newick = build_newick(node.left, "", node.dist, leaf_names)
                right_newick = build_newick(node.right, "", node.dist, leaf_names)
                return "(%s,%s):%.6f%s" % (left_newick, right_newick, parent_dist - node.dist, newick)

        tree = sch.to_tree(linkage_matrix, rd=False)
        newick_str = build_newick(tree, ";", tree.dist, labels)
        return newick_str

    # Convert and save as Newick file
    newick_tree = linkage_to_newick(linkage_matrix, genome_list)  # genome_list = your original labels
    with open("/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_confirmation/frankenstein/sister_species/cluster_tree.newick", "w") as f:
        f.write(newick_tree)

    # Extract flat clusters based on the MASH distance threshold
    cluster_labels = sch.fcluster(linkage_matrix, t = 1, criterion='distance')

    # Organize species into clusters
    clusters = defaultdict(set)
    for genome, cluster_id in zip(genome_list, cluster_labels):
        clusters[cluster_id].add(genome)

    # Write clusters a csv output. Col 1 is the cluster ID, Col 2 is the genome ID.
    with open(args.output, 'w') as f:
        f.write('Cluster,Genome\n')
        for cluster_id, genomes in clusters.items():
            for genome in genomes:
                f.write(f'{cluster_id},{genome}\n')
    print(f"Clusters written to {args.output}")


