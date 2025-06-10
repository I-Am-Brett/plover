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
import re
from make_gene_matrix import make_matrix
import logging

def strip_all_extensions(filename):
    base = filename
    while True:
        base, ext = os.path.splitext(base)
        if ext == "":
            break
    return base

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Add outgroups to the gene presence/absence matrix.')
    parser.add_argument('--clusters', type=str, help='Path to the clusters file (CSV).')
    parser.add_argument('--species', type=str, help='Path to the disjoint species file')
    parser.add_argument('--genes', type=str, help='Path to the gene trees file.')
    parser.add_argument('--genes-key', type=str, help='Path to the gene names file (newline-delimitted... same order as the genes file).')
    parser.add_argument('--type', type=str, help='Master or subclades.')
    parser.add_argument('--output-families', type=str, help='Path to the output directory.')
    parser.add_argument('--output-genes', type=str, help='Path to the outgroups file.')
    args = parser.parse_args()

    # Logging setup
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in the gene presence/absence matrix
    matrix, nucleotides = make_matrix(args.genes, args.genes_key, args.species)

    # Read in the species file
    species = defaultdict(list)
    if args.type == 'backbone':
        clusters = pd.read_csv(args.clusters)
        for _, rows in clusters.iterrows():
            cluster_name, genome_name = rows['cluster_id'], rows['representative']
            species['backbone'].append(genome_name)
    else:
        # The species file is a CSV with the columns "subclade" and "genome" (unlabelled)
        clusters = pd.read_csv(args.clusters, header=None, names=['subclade', 'genome'])
        for _, rows in clusters.iterrows():
            species[rows['subclade']].append(rows['genome'])

    # Pre-load all gene trees
    all_gene_tree_objects = {}
    all_gene_names = []

    with open(args.genes_key, 'r') as gene_names_file:
        for line in tqdm(gene_names_file, desc="Processing gene names", unit="file"):
            gene_name_with_extension = line.strip()
            gene_name = strip_all_extensions(gene_name_with_extension)
            all_gene_names.append(gene_name)
    logging.info(f"First 10 gene names: {all_gene_names[:10]}")


    with open(args.genes, 'r') as gene_trees_file:
        for i, line in enumerate(tqdm(gene_trees_file, desc="Processing gene trees")):
            gene_tree_line = line.strip()
            if gene_tree_line:
                gene_name = all_gene_names[i]
                all_gene_tree_objects[gene_name] = ete3.Tree(gene_tree_line, format=1)
    
    all_gene_tree_species_names = {}
    for gene_tree in tqdm(all_gene_tree_objects.keys(), desc="Pre-learning gene tree leaf names"):
        gene_tree_species = [leaf for leaf in all_gene_tree_objects[gene_tree].get_leaf_names()]
        all_gene_tree_species_names[gene_tree] = gene_tree_species

    # Create the output directories
    if args.type == 'backbone':
        os.makedirs(args.output_families, exist_ok=True)
        os.makedirs(args.output_genes, exist_ok=True)

    for cluster in tqdm(species.keys(), desc="Processing clusters"):
        os.makedirs(os.path.join(args.output_genes, str(cluster)), exist_ok=True)

        # Determine the species in the cluster
        cluster_species = set(species[cluster])
        logging.info(f"Processing cluster {cluster} with species: {', '.join(cluster_species)}")

        # Create copy of the matrix with only the cluster species and get the genes to use
        matrix_copy = matrix.copy()
        matrix_copy = matrix_copy.loc[:, matrix_copy.columns.isin(cluster_species)]
        genes_to_use = matrix_copy.index[matrix_copy.any(axis=1)].tolist()
        logging.info(f"Cluster {cluster} has {len(genes_to_use)} genes to use.")

        # Loop through each gene tree that is used by the cluster
        for gene in genes_to_use:
            if str(gene) in all_gene_tree_objects.keys():
                active_tree = all_gene_tree_objects[str(gene)].copy()
                active_tree_species_to_keep = [active_tree_leaf for active_tree_leaf in all_gene_tree_species_names[str(gene)] if active_tree_leaf.split('_')[0] in cluster_species]

                if len(active_tree_species_to_keep) >3:
                    active_tree.prune(active_tree_species_to_keep)
                    active_tree.write(outfile=os.path.join(args.output_genes, str(cluster), f"{gene}.tree.pruned"))
        logging.info(f"Finished processing cluster {cluster}.")


    # Create the families file.
    for folder in os.listdir(os.path.join(args.output_genes)):
        if folder not in species.keys():
            continue

        gene_trees = [os.path.join(args.output_genes, folder, gene) for gene in os.listdir(os.path.join(args.output_genes, folder)) if gene.endswith(".tree.pruned")]

        if len(gene_trees) > 0:
            with open(os.path.join(args.output_families, f"families_{folder}.txt"), 'w') as fam_file:
                fam_file.write(f"[FAMILIES]\n")
                for i, gene in enumerate(gene_trees):
                    fam_file.write(f"- family_{i}\n")
                    fam_file.write(f"starting_gene_tree = {gene}\n")
        logging.info(f"Families file for {folder} written to {os.path.join(args.output_families, f'families_{folder}.txt')}.")