import os
import argparse
import numpy as np
import pandas as pd
from tqdm import tqdm
from ete3 import Tree
from collections import defaultdict

parser = argparse.ArgumentParser(description='Create a gene presence/absence matrix from gene trees.')
parser.add_argument('--input', type=str, help='Path to the input directory containing gene trees.')
parser.add_argument('--output', type=str, help='Path to the output directory.')
args = parser.parse_args()

# Read in the gene trees and make a gene presence/absence matrix (columns are species, rows are genes, 1 indicates presence, 0 indicates absence)
# First, create a list of all the gene trees (All the .contree files in the input directory)
gene_trees = os.listdir(args.input)
gene_trees = [os.path.join(args.input, x) for x in gene_trees if x.endswith('.contree')]

# Iterate through every gene tree and create a dictionary of gene trees and the species present in them (key = gene tree, value = set of species)... also make a set of all species
all_species = set()
gene_tree_dict = defaultdict(set)
for gene_tree in tqdm(gene_trees, desc="Reading gene trees"):
    with open(gene_tree, 'r') as f:
        try:
            tree = Tree(f.readline().strip())
        except:
            print(f"Malformed tree in {gene_tree}, won't be using it")
            continue
        for leaf in tree:
            species, gene = leaf.name.split('_')
            all_species.add(species)
            gene_tree_dict[gene_tree].add(species)

# Convert the set of all species to a sorted list
all_species = sorted(list(all_species))
# Create a binary matrix of shape (number of gene trees, number of species)
binary_matrix = np.zeros((len(gene_trees), len(all_species)), dtype=bool)
# Iterate through the gene tree dictionary and fill in the binary matrix
for i, gene_tree in enumerate(gene_tree_dict):
    for species in gene_tree_dict[gene_tree]:
        binary_matrix[i, all_species.index(species)] = 1

# Save the binary matrix to a CSV file in output/0/matrices/original.csv AND output/0/matrices/final.csv
# Will need to A. make the output directory and B. create the matrices directory
os.makedirs(os.path.join(args.output), exist_ok=True)
os.makedirs(os.path.join(args.output, '0'), exist_ok=True)
os.makedirs(os.path.join(args.output, '0', 'matrices'), exist_ok=True)
matrix_df = pd.DataFrame(binary_matrix, index=[os.path.basename(x) for x in gene_trees], columns=all_species)
matrix_df.to_csv(os.path.join(args.output, '0', 'matrices', 'original.csv'), index=True)
matrix_df.to_csv(os.path.join(args.output, '0', 'matrices', 'final.csv'), index=True)

os.makedirs(os.path.join(args.output, 'genome_lists'), exist_ok=True)
with open(os.path.join(args.output, 'genome_lists', 'set_0.txt'), 'w') as f:
    for species in all_species:
        f.write(f"{species}\n")