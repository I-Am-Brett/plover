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
import networkx as nx
import re

if __name__ == '__main__':
    #Parse arguments
    parser = argparse.ArgumentParser(description='Prepare a list of genomes for use in the Frankenstein pipeline.')
    parser.add_argument('--matrix', type=str, help='Path to the gene presence/absence matrix (CSV).')
    parser.add_argument('--output', type=str, help='Path to the output directory.')
    parser.add_argument('--nucleotide-list', type=str, help='The nucleotide directory paths.')
    args = parser.parse_args()

    #Read in the nucleotide list as a dictionary.
    #The nucleotide list is a newline-separated list of genome file paths.
    #Need to determine the genome ID from the file path.
    #The last part of the file path is the genome ID (without special characters) (e.g. /path/to/my_genome_file.fasta -> mygenomefile)
    #The key is the genome ID, the value is the genome file path
    nucleotides = {}
    with open(args.nucleotide_list, 'r') as f:
        for line in tqdm(f, desc='Reading nucleotide list', total=sum(1 for line in open(args.nucleotide_list))):
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = os.path.splitext(genome_id)[0]
            genome_id = re.sub(r'\W+', '', genome_id)
            nucleotides[genome_id] = file_path

    #Read in the gene presence/absence matrix
    #The matrix should be in the format of rows = genes, columns = genomes
    #The first column is the gene ID, the first row is the genome ID
    #The rest of the matrix is True and False indicating presence/absence of the gene family in the genome
    matrix = pd.read_csv(args.matrix, index_col=0)

    # Convert True and False to 1s and 0s
    matrix = matrix.astype(int)

    # Remove any columns that are all 0s
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]

    #Identify disjoint sets of genomes (genomes that share no gene families with genomes outside the set using single-linkage clustering)
    #This is done by creating a graph where the nodes are genomes and the edges are the number of gene families shared between the genomes
    #The graph is then clustered using single-linkage clustering
    #The disjoint sets are the connected components of the graph
    G = nx.Graph()
    for genome in tqdm(matrix.columns, desc='Creating graph nodes', total=len(matrix.columns)):
        G.add_node(genome)
    for i in tqdm(range(len(matrix.columns)), desc='Creating graph edges', total=len(matrix.columns)):
        for j in range(i+1, len(matrix.columns)):
            shared_genes = sum(matrix[matrix.columns[i]] & matrix[matrix.columns[j]])
            if shared_genes > 0:
                G.add_edge(matrix.columns[i], matrix.columns[j], weight=shared_genes)
    
    #Use scipy single-linkage clustering
    binary_matrix = matrix.to_numpy().T  # Transpose: genomes as rows

    # Compute Jaccard Distance using scipy (vectorized, efficient)
    distances = ssd.pdist(binary_matrix, metric="jaccard")  # Condensed distance matrix

    # Perform single-linkage clustering
    linkage_matrix = sch.linkage(distances, method='single')
    clusters = sch.fcluster(linkage_matrix, t=1-1e-14, criterion='distance') # Any connection is a connection!!!

    disjoint_sets = {}
    for genome, cluster_id in zip(matrix.columns, clusters):
        disjoint_sets.setdefault(cluster_id, set()).add(genome)
    
    disjoint_sets = list(disjoint_sets.values())

    #Write out the disjoint sets to file
    #Every disjoint set is its own file
    #The file contains the genome paths in newline-separated format
    print(f'Writing disjoint sets to {args.output}')
    for i, disjoint_set in enumerate(disjoint_sets):
        with open(os.path.join(args.output, f'set_{i}.txt'), 'w') as f:
            for genome in disjoint_set:
                f.write(f'{nucleotides[genome]}\n')