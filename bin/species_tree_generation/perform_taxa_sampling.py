#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os
from tqdm import tqdm
import ete3
from collections import defaultdict
import logging
import datetime

def prune_off_taxon_only_speciesrax(taxon, gene_trees, output_genes):
    """
    Prune a specific taxon off every gene tree and save the pruned trees to output_file
    """
    os.makedirs(output_genes, exist_ok=True)
    for gene, tree in gene_trees.items():
        pruned_tree = tree.copy()
        pruned_tree.prune([leaf for leaf in pruned_tree.get_leaves() if leaf.name.split('_')[0] != taxon])
        gene_tree_path = os.path.join(output_genes, f"{gene}.tree")
        pruned_tree.write(format=1, outfile=gene_tree_path)

def prune_off_taxon(taxon, gene_trees, output_genes):
    """
    Prune a specific taxon off every gene tree and save the pruned trees to output_file
    """
    with open(output_genes, 'w') as f:
        for gene, tree in gene_trees.items():
            pruned_tree = tree.copy()
            pruned_tree.prune([leaf for leaf in pruned_tree.get_leaves() if leaf.name.split('_')[0] != taxon])
            newick = pruned_tree.write(format=1).strip()
            f.write(f'{newick}\n')

def perform_taxa_sampling(input_file, output_dir, perform_sampling, genes, gene_names, species_tree_type):
    """
    Perform taxa sampling on the input file
    e.g., create copies of the input file in a subdirectory of the output_dir with one taxa removed each time. name the subdirectory with the taxa removed.
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    with open(input_file, 'r') as infile:
        taxa = infile.readlines()

    taxa = [taxon.strip() for taxon in taxa if taxon.strip()]  # Remove empty lines and strip whitespace
    
    # Preload every gene tree in the gene files
    gene_names = []
    with open(args.gene_names, 'r') as gene_names_file:
        for line in tqdm(gene_names_file, desc="Processing gene names", unit="file"):
            gene_names.append(line.strip())
    gene_trees = {}
    with open(genes, 'r') as gene_trees_file:
        for i, line in enumerate(tqdm(gene_trees_file, desc="Processing gene trees")):
            gene = line.strip()
            tree = ete3.Tree(gene, format=1)
            corresponding_gene_name = gene_names[i]
            gene_trees[corresponding_gene_name] = tree

    if perform_sampling == True:
        for taxon in tqdm(taxa, desc="Processing taxa"):
            taxon_name = taxon.split('/')[-1].split('.')[0]
            taxa_output_dir = os.path.join(output_dir, taxon_name)
            os.makedirs(taxa_output_dir, exist_ok=True)
            output_file = os.path.join(taxa_output_dir, "genome_list.txt")
            with open(output_file, 'w') as outfile:
                for other_taxon in taxa:
                    if other_taxon != taxon:
                        outfile.write(other_taxon + '\n')
            
            if species_tree_type == "speciesrax_only":
                prune_off_taxon_only_speciesrax(taxon_name, gene_trees, os.path.join(taxa_output_dir, 'genes'))
            else:
                prune_off_taxon(taxon_name, gene_trees, os.path.join(taxa_output_dir, 'all_gene_trees.txt'))
            
    full_output_path = os.path.join(output_dir, "full")
    os.makedirs(full_output_path, exist_ok=True)
    full_output_file = os.path.join(full_output_path, "genome_list.txt")
    with open(full_output_file, 'w') as outfile:
        for taxon in taxa:
            outfile.write(taxon + '\n')
    # Symlink the original genes file to the full output directory
    if genes:
        full_genes_file = os.path.join(full_output_path, "all_gene_trees.txt")
        os.symlink(genes, full_genes_file)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Perform taxa sampling on a genome list file.")
    parser.add_argument("--input", type=str, help="Path to the input genome list file.")
    parser.add_argument("--output", type=str, help="Directory to save the output files.")
    parser.add_argument("--perform-sampling", type=str, default=False, help="Flag to perform taxa sampling. Default is False.")
    parser.add_argument("--genes", type=str, help="Path to the genes file")
    parser.add_argument("--species-tree-type", type=str, help="speciesrax_only or large_tree", default="speciesrax_only", choices=["speciesrax_only", "large_tree"])
    parser.add_argument("--gene-names", type=str, help="Path to the gene names file", default=None)

    args = parser.parse_args()

    # Logging setup
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    logging.info(f"perform taxa sampling = {args.perform_sampling}")
    if args.perform_sampling.lower() == 'True':
        args.perform_sampling = True
    elif args.perform_sampling.lower() == 'False':
        args.perform_sampling = False
    perform_taxa_sampling(args.input, args.output, args.perform_sampling, args.genes, args.gene_names, args.species_tree_type)
