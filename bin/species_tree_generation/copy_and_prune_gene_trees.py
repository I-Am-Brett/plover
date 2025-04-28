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
import ete3
import copy
from tqdm import tqdm

def strip_all_extensions(filename):
    base = filename
    while True:
        base, ext = os.path.splitext(base)
        if ext == "":
            break
    return base

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Add outgroups to the gene presence/absence matrix.')
    parser.add_argument('--matrix', type=str, help='Path to the gene presence/absence matrix (CSV).')
    parser.add_argument('--species', type=str, help='Path to the clusters file (CSV).')
    parser.add_argument('--genes', type=str, help='Path to the gene trees.')
    parser.add_argument('--type', type=str, help='Master or subclades.')
    parser.add_argument('--output-families', type=str, help='Path to the output directory.')
    parser.add_argument('--output-genes', type=str, help='Path to the outgroups file.')
    args = parser.parse_args()

    # Read in the gene presence/absence matrix
    matrix = pd.read_csv(args.matrix, index_col=0)

    # Read in the species file
    species = defaultdict(list)
    if args.type == 'master':
        # The species file is a plain newline-separated list of species
        with open(args.species, 'r') as species_file:
            for line in species_file:
                species['master'].append(line.strip())
    else:
        # The species file is a CSV with the columns "subclade" and "genome" (unlabelled)
        clusters = pd.read_csv(args.species, header=None, names=['subclade', 'genome'])
        for _, rows in clusters.iterrows():
            species[rows['subclade']].append(rows['genome'])

    # Loop through each cluster and identify what species are present using the clusters dict.
    # Determine which gene trees have 4 or more species in that cluster using the matrix.
    # Open the gene tree file and prune out any species that aren't the "cluster" species... (The leaf names are in the format "{Genome ID}_{Gene ID}" so need to split on the underscore)
    # Do a check that there are at least 4 species in the tree after pruning and note the species.
    # Write the pruned tree to the path "{output}/pruned_trees/{cluster}/{gene_tree}.pruned"
    # Append "gene tree xyz used with abc species" to a log file "{output}/logs/{cluster}.txt"

    # Pre-load all gene trees
    all_gene_tree_objects = {}
    for root, dirs, files in tqdm(os.walk(args.genes), desc="Pre-loading gene trees"):
        for file in files:
            if file.endswith(".contree"):
                gene_tree_basename = strip_all_extensions(file)
                all_gene_tree_objects[gene_tree_basename] = ete3.Tree(os.path.join(root, file), format=1)
    #all_gene_tree_objects = {os.path.splitext(os.path.splitext(gene)[0])[0]: ete3.Tree(os.path.join(args.genes, gene), format=1) for gene in tqdm(all_gene_tree_paths, desc="Pre-loading gene trees")}
    #all_gene_tree_objects = {gene: ete3.Tree(os.path.join(args.genes, gene), format=1) for gene in tqdm(all_gene_tree_paths, desc="Pre-loading gene trees")}
    all_gene_tree_species_names = {}
    for gene_tree in tqdm(all_gene_tree_objects.keys(), desc="Pre-learning gene tree leaf names"):
        gene_tree_species = [leaf for leaf in all_gene_tree_objects[gene_tree].get_leaf_names()]
        all_gene_tree_species_names[gene_tree] = gene_tree_species

    # Create the output directories
    if args.type == 'master':
        os.makedirs(args.output_families, exist_ok=True)
        os.makedirs(args.output_genes, exist_ok=True)

    for cluster in tqdm(species.keys(), desc="Processing clusters"):
        os.makedirs(os.path.join(args.output_genes, str(cluster)), exist_ok=True)

        # Determine the species in the cluster
        cluster_species = set(species[cluster])

        # Create copy of the matrix with only the cluster species and get the genes to use
        matrix_copy = matrix.copy()
        matrix_copy = matrix_copy.loc[:, matrix_copy.columns.isin(cluster_species)]
        genes_to_use = matrix_copy.index[matrix_copy.any(axis=1)].tolist()

        # Loop through each gene tree that is used by the cluster
        for gene in genes_to_use:
            if str(gene) in all_gene_tree_objects.keys():
                active_tree = all_gene_tree_objects[str(gene)].copy()
                active_tree_species_to_keep = [active_tree_leaf for active_tree_leaf in all_gene_tree_species_names[str(gene)] if active_tree_leaf.split('_')[0] in cluster_species]

                if len(active_tree_species_to_keep) >3:
                    active_tree.prune(active_tree_species_to_keep)
                    active_tree.write(outfile=os.path.join(args.output_genes, str(cluster), f"{gene}.tree.pruned"))


    # Create the families file.
    # Loop through each tree folder
    for folder in os.listdir(os.path.join(args.output_genes)):
        if folder not in species.keys():
            continue
        gene_trees = [os.path.join(args.output_genes, folder, gene) for gene in os.listdir(os.path.join(args.output_genes, folder)) if gene.endswith(".tree.pruned")]
        if len(gene_trees) > 0:
            # Open the families file for writing
            with open(os.path.join(args.output_families, f"families_{folder}.txt"), 'w') as fam_file:
                fam_file.write(f"[FAMILIES]\n")
                # Loop through each gene tree
                for i, gene in enumerate(gene_trees):
                    fam_file.write(f"- family_{i}\n")
                    fam_file.write(f"starting_gene_tree = {gene}\n")