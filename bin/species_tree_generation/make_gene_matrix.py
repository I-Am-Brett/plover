#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import pandas as pd
import numpy as np
import os
import logging
from tqdm import tqdm
import re
from ete3 import Tree

def make_matrix(gene_trees, gene_names, nucleotide_list):
    nucleotides = {}

    with open(nucleotide_list, 'r') as f:
        for line in tqdm(f, desc="Processing genomes", unit="file"):
            file_path = line.strip()
            genome_id = os.path.basename(file_path)
            genome_id = genome_id.split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides[genome_id] = file_path

    # Make a list of all species from the nucleotide files.
    all_species = list(nucleotides.keys())
    all_species = sorted(all_species)
    species_to_idx = {sp: idx for idx, sp in enumerate(all_species)}
    
    # Read the gene tree names file and save to a list.
    gene_tree_names = []
    with open(gene_names, 'r') as f:
        for line in tqdm(f, desc="Processing gene names", unit="file"):
            gene_tree_names.append(line.strip().split('.')[0])
    
    # Make the binary matrix
    logging.info("Building binary matrix")
    binary_matrix = np.zeros((len(gene_tree_names), len(all_species)), dtype=bool)
    with open(gene_trees, 'r') as f:
        for i, line in enumerate(tqdm(f, desc="Building binary matrix", total=len(gene_tree_names))):
            gene_tree = line.strip()
            tree = Tree(gene_tree, format=1)
            species_in_tree = set(leaf.name.split('_')[0] for leaf in tree.get_leaves())
            species_in_tree_indices = [species_to_idx[sp] for sp in species_in_tree if sp in species_to_idx]
            binary_matrix[i, species_in_tree_indices] = True

    # Convert binary matrix into pandas DataFrame
    logging.info("Assigning species and gene IDs to the matrix")
    matrix = pd.DataFrame(binary_matrix, index=[os.path.basename(x).split('.')[0] for x in gene_tree_names], columns=all_species)

    matrix = matrix.astype(int)

    logging.info("Removing columns that are all 0s (Species with no genes)")
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]
    logging.info(f"Matrix shape after removing empty columns: {matrix.shape}")

    return matrix, nucleotides