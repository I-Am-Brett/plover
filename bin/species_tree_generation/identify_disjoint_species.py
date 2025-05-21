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
from ete3 import Tree
from pathlib import Path

if __name__ == '__main__':
    #Parse arguments
    parser = argparse.ArgumentParser(description='Prepare a list of genomes for use in the Frankenstein pipeline.')
    parser.add_argument('--gene_trees', type=str, help='Path to the gene presence/absence matrix (CSV).')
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

    gene_trees = []
    for root, dirs, files in os.walk(args.gene_trees):
        for file in files:
            if file.endswith('.contree'):
                gene_trees.append(os.path.join(root, file))
    gene_trees = sorted(gene_trees)

    all_species = list(nucleotides.keys())
    all_species = sorted(all_species)
    species_to_idx = {sp: idx for idx, sp in enumerate(all_species)}
    gene_trees = sorted(Path(args.gene_trees).rglob('*.contree'))
    binary_matrix = np.zeros((len(gene_trees), len(all_species)), dtype=bool)
    leaf_pattern = re.compile(r'(?<=[(,])([A-Za-z0-9\-\.]+_[A-Za-z0-9\-\.]+)(?=[:),])')


    for i, path in enumerate(tqdm(gene_trees, desc="Building matrix")):
        try:
            with path.open('r') as f:
                tree_str = f.readline().strip()
            matches = leaf_pattern.findall(tree_str)
        except:
            tqdm.write(f"Bad tree: {path}")
            continue
        for leaf in matches:
            species = leaf.split('_', 1)[0]
            idx = species_to_idx.get(species)
            if idx is not None:
                binary_matrix[i, idx] = True

    #Create a pandas DataFrame from the numpy matrix
    #The index is the gene ID
    #The columns are the species
    print("Assigning species and gene IDs to the matrix")
    matrix = pd.DataFrame(binary_matrix, index=[os.path.basename(x).split('.')[0] for x in gene_trees], columns=all_species)

    # Convert True and False to 1s and 0s
    print("Converting boolean matrix to integer matrix")
    matrix = matrix.astype(int)

    # Remove any columns that are all 0s
    print("Removing columns that are all 0s (Species with no genes)")
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]
    
    #Use scipy single-linkage clustering
    print("Creating cooccurrence matrix")
    binary_matrix = matrix.to_numpy().T  # Transpose: genomes as rows

    # Compute Jaccard Distance using scipy (vectorized, efficient)
    print("Computing Jaccard distance matrix")
    distances = ssd.pdist(binary_matrix, metric="jaccard")  # Condensed distance matrix

    # Perform single-linkage clustering
    print("Performing single-linkage clustering")
    linkage_matrix = sch.linkage(distances, method='single')
    print("Extracting clusters")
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
    


    #Create a gene presence/absence matrix for each disjoint set
    #The matrix is a binary matrix where 1 indicates the gene is present in the species and 0 indicates the gene is absent.
    #The matrix is in alphabetical order by species (columns) and genes (rows).
    #We can do this by filtering the original matrix by each disjoint set's species and writing out the matrix to a file.
    print("Creating gene presence/absence matrices for each disjoint set")
    for i, disjoint_set in enumerate(tqdm(disjoint_sets)):
        os.makedirs(os.path.join(args.frankenstein_folder, str(i)), exist_ok=True)
        os.makedirs(os.path.join(args.frankenstein_folder, str(i), "matrices"), exist_ok=True)
        matrix_subset = matrix[list(disjoint_set)]
        matrix_subset.to_csv(os.path.join(args.frankenstein_folder, str(i), "matrices", 'final.csv'))
    
    # Load the original matrix (CSV file in the same format as the above matrix)
    matrix = pd.read_csv(args.original_matrix, index_col=0)
    matrix = matrix.loc[:, (matrix != 0).any(axis=0)]

    # Delete any columns if the species does not appear in any disjoint set
    species_to_delete = set(matrix.columns) - set([species for disjoint_set in disjoint_sets for species in disjoint_set])
    matrix = matrix.drop(columns=species_to_delete)

    # Make sure the columns are in alphabetical order
    matrix = matrix[sorted(matrix.columns)]
    
    # Create a new matrix for each disjoint set
    for i, disjoint_set in enumerate(disjoint_sets):
        matrix_subset = matrix[list(disjoint_set)]
        matrix_subset.to_csv(os.path.join(args.frankenstein_folder, str(i), "matrices", 'original.csv'))