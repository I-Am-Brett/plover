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
import logging
from tqdm import tqdm
import re
from pathlib import Path
from ete3 import Tree
from scipy.sparse import csr_matrix
import networkx as nx

# FAST Union-Find implementation
class UnionFind:
    def __init__(self, elements):
        self.parent = {e: e for e in elements}

    def find(self, x):
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, x, y):
        px, py = self.find(x), self.find(y)
        if px != py:
            self.parent[py] = px

    def groups(self):
        from collections import defaultdict
        out = defaultdict(set)
        for x in self.parent:
            out[self.find(x)].add(x)
        return list(out.values())

# Setup logging
def setup_logging():
    loglevel = logging.INFO
    logging.basicConfig(
        level=loglevel,
        format='%(asctime)s %(levelname)s: %(message)s',
        datefmt='%Y/%m/%d %I:%M:%S %p'
    )

if __name__ == '__main__':
    setup_logging()

    #Parse arguments
    parser = argparse.ArgumentParser(description='Prepare a list of genomes for use in the Frankenstein pipeline.')
    parser.add_argument('--gene-trees', type=str, help='Path to the gene trees file')
    parser.add_argument('--gene-names', type=str, help='Path to the gene names file.')
    parser.add_argument('--output', type=str, help='Path to the output directory.')
    parser.add_argument('--original-matrix', type=str, help='Path to the original gene presence/absence matrix (CSV).')
    parser.add_argument('--nucleotide-list', type=str, help='The nucleotide directory paths.')
    parser.add_argument('--frankenstein-folder', type=str, help='The Frankenstein folder.')
    args = parser.parse_args()

    #Read in the nucleotide list as a dictionary.
    #The nucleotide list is a newline-separated list of genome file paths.
    #Need to determine the genome ID from the file path.
    #The last part of the file path is the genome ID (without special characters) (e.g. /path/to/my_genome_file.fasta -> mygenomefile)
    #The key is the genome ID, the value is the genome file path
    nucleotides = {}
    with open(args.nucleotide_list, 'r') as f:
        for line in f:
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = genome_id.split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides[genome_id] = file_path

    #Read in all the .contree files in the gene_trees directory.
    #All the tree leaves are in the format "species_GeneID"
    #Identify which species are present with which genes and create a gene presence/absence matrix in numpy format.
    #The matrix is a binary matrix where 1 indicates the gene is present in the species and 0 indicates the gene is absent.
    #The matrix is in alphabetical order by species (columns) and genes (rows).

    all_species = list(nucleotides.keys())
    all_species = sorted(all_species)
    species_to_idx = {sp: idx for idx, sp in enumerate(all_species)}
    
    # Read the gene tree names file and save to a list.
    gene_tree_names = []
    with open(args.gene_trees, 'r') as f:
        for line in f:
            gene_tree_names.append(line.strip().split('.')[0])
    
    # Make the binary matrix
    logging.info("Building binary matrix")
    binary_matrix = np.zeros((len(gene_tree_names), len(all_species)), dtype=bool)
    with open(args.gene_trees, 'r') as f:
        for i, line in enumerate(tqdm(f, desc="Building binary matrix", total=len(gene_tree_names))):
            gene_tree = line.strip()
            tree = Tree(gene_tree)
            species_in_tree = set(leaf.name.split('_')[0] for leaf in tree.get_leaves())
            species_in_tree_indices = [species_to_idx[sp] for sp in species_in_tree]
            binary_matrix[i, species_in_tree_indices] = True

    # Convert binary matrix into pandas DataFrame
    logging.info("Assigning species and gene IDs to the matrix")
    matrix = pd.DataFrame(binary_matrix, index=[os.path.basename(x).split('.')[0] for x in gene_tree_names], columns=all_species)
    matrix = matrix.astype(int)

    logging.info("Removing columns that are all 0s (Species with no genes)")
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]
    logging.info(f"Matrix shape after removing empty columns: {matrix.shape}")

    # REPLACEMENT: Disjoint sets via union-find
    logging.info("Clustering species by shared gene presence (fast union-find)")
    binary_matrix = matrix.to_numpy().T  # species as rows
    species = list(matrix.columns)

    # Convert to sparse matrix
    sparse = csr_matrix(binary_matrix)

    # Compute similarity matrix (dot product): A @ A.T is pairwise counts of shared genes
    similarity = sparse @ sparse.T

    # Build graph: add edge if any nonzero overlap
    G = nx.Graph()
    G.add_nodes_from(species)
    rows, cols = similarity.nonzero()

    for i, j in zip(rows, cols):
        if i < j:  # Avoid self-loops and duplicates
            G.add_edge(species[i], species[j])

    # Connected components = disjoint sets
    disjoint_sets = [set(component) for component in nx.connected_components(G)]

    # Write out disjoint sets
    logging.info(f'Writing disjoint sets to {args.output}')
    for i, disjoint_set in enumerate(disjoint_sets):
        with open(os.path.join(args.output, f'set_{i}.txt'), 'w') as f:
            for genome in disjoint_set:
                f.write(f'{nucleotides[genome]}\n')

    # Write out a csv file with the disjoint sets to the frankenstein folder
    logging.info(f'Writing disjoint sets summary CSV to {args.frankenstein_folder}')
    with open(os.path.join(args.frankenstein_folder, 'disjoint_sets.csv'), 'w') as f:
        f.write('set_id,species\n')
        for i, disjoint_set in enumerate(disjoint_sets):
            for genome in disjoint_set:
                f.write(f'{i},{genome}\n')

    # Write gene presence/absence matrix per disjoint set
    logging.info("Creating gene presence/absence matrices for each disjoint set")
    for i, disjoint_set in enumerate(tqdm(disjoint_sets)):
        os.makedirs(os.path.join(args.frankenstein_folder, str(i)), exist_ok=True)
        os.makedirs(os.path.join(args.frankenstein_folder, str(i), "matrices"), exist_ok=True)
        matrix_subset = matrix[list(disjoint_set)]
        matrix_subset.to_csv(os.path.join(args.frankenstein_folder, str(i), "matrices", 'final.csv'))

    # Load original matrix and clean it
    matrix = pd.read_csv(args.original_matrix, index_col=0)
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]

    # Drop unused species
    species_to_delete = set(matrix.columns) - set([species for disjoint_set in disjoint_sets for species in disjoint_set])
    matrix = matrix.drop(columns=species_to_delete)
    matrix = matrix[sorted(matrix.columns)]

    # Save original matrix per disjoint set
    for i, disjoint_set in enumerate(disjoint_sets):
        matrix_subset = matrix[list(disjoint_set)]
        matrix_subset.to_csv(os.path.join(args.frankenstein_folder, str(i), "matrices", 'original.csv'))