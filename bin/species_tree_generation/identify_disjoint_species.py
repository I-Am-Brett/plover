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
from make_gene_matrix import make_matrix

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
    parser.add_argument('--nucleotide-list', type=str, help='The nucleotide directory paths.')
    parser.add_argument('--frankenstein-folder', type=str, help='The Frankenstein folder.')
    args = parser.parse_args()

    matrix, nucleotides = make_matrix(args.gene_trees, args.gene_names, args.nucleotide_list)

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
    os.makedirs(args.output, exist_ok=True)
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

    logging.info("Identifying genes for each disjoint set")
    disjoint_gene_names = {i: set() for i in range(len(disjoint_sets))}
    disjoint_genes = {i: set() for i in range(len(disjoint_sets))}
    for i, disjoint_set in enumerate(disjoint_sets):
        for genome in disjoint_set:
            # Get the gene names for this genome
            gene_names = matrix.index[matrix.loc[:, genome] == 1].tolist()
            disjoint_gene_names[i].update(gene_names)

    # Open the gene trees file and the gene names file.
    # Loop through the disjoint_gene_names, identify the row number that matches the gene name, and save the corresponding gene tree line to the disjoint_genes dictionary.
    logging.info("Identifying gene trees for each disjoint set")
    for i, disjoint_set in tqdm(enumerate(disjoint_sets), desc="Processing disjoint sets", total=len(disjoint_sets)):
        gene_positions = []
        os.makedirs(os.path.join(args.frankenstein_folder, str(i)), exist_ok=True)
        with open(os.path.join(args.frankenstein_folder, str(i), "gene_names.txt"), 'w') as writing_gene_names_file:
            with open(args.gene_names, 'r') as reading_gene_names_file:
                # Loop through the gene names file and identify rows that have the same gene name as the disjoint set's gene names
                for j, line in enumerate(reading_gene_names_file):
                    gene_name = line.strip().split('.')[0]
                    if gene_name in disjoint_gene_names[i]:
                        gene_positions.append(j)
                        writing_gene_names_file.write(f"{gene_name}\n")
        with open(os.path.join(args.frankenstein_folder, str(i), "all_gene_trees.txt"), 'w') as writing_gene_trees_file:
            with open(args.gene_trees, 'r') as reading_gene_trees_file:
                for j, line in enumerate(reading_gene_trees_file):
                    if j in gene_positions:
                        writing_gene_trees_file.write(line.strip() + '\n')