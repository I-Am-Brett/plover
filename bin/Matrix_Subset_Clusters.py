#!/usr/bin/env python3

import argparse
import datetime
import logging
from tqdm import tqdm, utils
from concurrent.futures import ThreadPoolExecutor
import sys
import os
import numpy as np
import pandas as pd
import re
from pympler import asizeof
from collections import defaultdict

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

# Make a nicely formatted progress bar.
def get_custom_prefix():
    current_time = f"{datetime.datetime.now().strftime("%Y/%m/%d %I:%M:%S %p")} INFO"
    return current_time
    
#Read each fasta file
#Get the species names from the fasta file's headings by looking for writing before "_" in lines starting with ">"
#Add each species name to a set containing all the species names
#Convert the species names set to a list so we can alphabetise it
def get_species_name_from_file(file, pattern):
    species_names = set()
    with open(file, "r") as f:
        for line in f:
            match = pattern.match(line)
            if match:
                species_names.add(match.group(1))
    return species_names

def get_species_names_list(all_cluster_files, threads):
    species_names = set()
    pattern = re.compile(r'^>([^_]+)')
    with ThreadPoolExecutor(max_workers = threads) as executor:
        jobs = [executor.submit(get_species_name_from_file, file, pattern) for file in all_cluster_files]
        for job in tqdm(jobs, bar_format="\033[94m"+ get_custom_prefix() + "\033[0m: {bar}|\033[94m{n_fmt}/{total_fmt} {percentage:3.0f}% [{elapsed} {rate_fmt}{postfix}]"):
            species_names.update(job.result())
        return sorted(list(species_names))

#For every species name in each cluster file:
    #Check if the file is going to be excluded due to multiple copy genes
    #Get index of species name in species_names list and index of gene in all_cluster_files list.
    #Set matching row/column in matrix to 1. 
#(Technically, the matrix itself does not have any indication for where the species names are, but the species_names list is ordered the same as the columns in the matrix, so the index of the species name in the list is the same as the column in the matrix. Same for the rows.)
def populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names, threads):
    species_index_map = {name: i for i, name in enumerate(species_names)} # Map species names to indices
    pattern = re.compile(r'^>([^_]+)')


    def process_file(file):
        gene_index = all_cluster_files.index(file)
        species_gene_counts = defaultdict(int)  # Count each occurence of a species per file (for identifying multiple copy genes)
        with open(file, "r") as f:
            for line in f:
                if pattern.match(line):
                    species_name = pattern.match(line).group(1)
                    species_gene_counts[species_name] += 1 # Count species occurences

                    # Exclude multiple copy genes if specified
                    if args.exclude_multiple_copy_genes and species_gene_counts[species_name] > 1:
                        break
            
            # Add file information to matrix
            else:
                for species_name, count in species_gene_counts.items():
                    species_index = species_index_map.get(species_name)
                    gene_presence_matrix[gene_index][species_index] = 1
    
    with ThreadPoolExecutor(max_workers = threads) as executor:
        list(tqdm(executor.map(process_file, all_cluster_files), bar_format="\033[94m"+ get_custom_prefix() + "\033[0m: {bar}|\033[94m{n_fmt}/{total_fmt} {percentage:3.0f}% [{elapsed} {rate_fmt}{postfix}]", total = len(all_cluster_files)))
        
    return gene_presence_matrix



def get_genes(gene_presence_matrix, species_names, threads):
    
    # Create score calculation function
    def calculate_score(gene_presence_matrix_copy, cooccurrence_matrix, i, scores):
        row = gene_presence_matrix_copy[i]
        rowmatrix = np.triu(np.outer(row, row), k = 1)
        tempmatrix = np.add(cooccurrence_matrix.copy(), rowmatrix)

        change_score = 0
        for j in scores:
            change_score = change_score + ((5-j) * (np.sum((cooccurrence_matrix == j) & (tempmatrix == j +1)))) 
        base_score = np.sum(rowmatrix)

        return change_score, base_score


    def get_scores(gene_presence_matrix_copy, coccurrence_matrix, scores, threads):
            row_1 = [1]
            with ThreadPoolExecutor(max_workers=threads) as executor:
                futures = [executor.submit(calculate_score, gene_presence_matrix_copy, cooccurrence_matrix, i, scores) for i in range(len(gene_presence_matrix))]
                for future in futures:
                    change_score, base_score = future.result()
                    change_scores.append(change_score)
                    base_scores.append(base_score)
            return change_scores, base_scores

    # First, make a second matrix, which is a cooccurrence matrix
    cooccurrence_matrix = np.zeros([len(species_names), len(species_names)], dtype=int)

    # Set up things
    chosen_rows = []
    scores = [0, 1, 2, 3, 4]
    gene_presence_matrix_copy = gene_presence_matrix.copy()
    logging.info(f"Calculating pairwise coverage scores for each gene")

    # For however many genes I want... 
    for i in tqdm(range(args.min_covers), bar_format="\033[94m"+ get_custom_prefix() + "\033[0m: {bar}|\033[94m{n_fmt}/{total_fmt} {percentage:3.0f}% [{elapsed} {rate_fmt}{postfix}]"):
        base_scores = []
        change_scores = []
        change_scores, base_scores = get_scores(gene_presence_matrix_copy, cooccurrence_matrix, scores, threads)
    
        if(max(change_scores) == 0):
            score = base_scores.index(max(base_scores))
        else:
            score = change_scores.index(max(change_scores))

        chosen_rows.append(score)
        cooccurrence_matrix = np.add(cooccurrence_matrix, np.triu(np.outer(gene_presence_matrix_copy[score], gene_presence_matrix_copy[score]), k = 1))

        # Make chosen row values = 0 of original matrix
        gene_presence_matrix_copy[score] = 0

    return chosen_rows, cooccurrence_matrix










if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--cluster-fasta-files', help='fasta file locations', required=True)
    parent_parser.add_argument('--min-covers', help='Do the set cover problem this many times, ensuring that, if possible, there is at least this many genes linking the entire set of genomes', type=int, required=True)
    parent_parser.add_argument('--disjoint-iterations', help='Check for, and attempt to resolve, disjointed species groups this many times', type=int, default = 1)
    parent_parser.add_argument('--output-directory', help='where to save the results', default = "")
    parent_parser.add_argument('--threads', help='how many threads to use during initial file reading and species list building', type=int, default = 1)
    parent_parser.add_argument('--exclude-multiple-copy-genes', help='Whether to include multiple copy genes (False), or only use single copy genes (True)', default = False)

    args = parent_parser.parse_args()

    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='\033[94m%(asctime)s %(levelname)s\033[0m: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in clusters from clusters directory
    fasta_path = args.cluster_fasta_files
    all_cluster_files = [os.path.join(fasta_path, file) for file in os.listdir(fasta_path) if file.endswith(".faa")]
    all_cluster_files = sorted(all_cluster_files)
    logging.info(f"Found {len(all_cluster_files)} cluster files")

    #Build the matrix using species names (columns) and gene groups (rows) 
    logging.info(f"Building list of unique species names from cluster files")
    species_names = get_species_names_list(all_cluster_files, args.threads)
    logging.info(f"Found {len(species_names)} species")
    
    logging.info(f"Building empty gene presence matrix")
    gene_presence_matrix = np.zeros([len(all_cluster_files), len(species_names)], dtype=int)
    logging.info(f"Empty matrix has {gene_presence_matrix.shape[0]} rows (genes) and {gene_presence_matrix.shape[1]} columns (species)")

    logging.info(f"Populating gene presence matrix")
    gene_presence_matrix = populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names, args.threads)
    #print(gene_presence_matrix)

    chosen_rows, cooccurrence_matrix = get_genes(gene_presence_matrix, species_names, args.threads)

    print(chosen_rows)
    print(cooccurrence_matrix)


    final_matrix = gene_presence_matrix[chosen_rows]

    # Convert the indices of the genes to use to the actual gene names
    final_genes = [all_cluster_files[i] for i in chosen_rows]
    with open(os.path.join(args.output_directory, '4_subsetted_clusters/orthology_clusters_subset'), 'w') as file:
        for gene in final_genes:
            file.write(gene + '\n')

    # Maths time
    #1. gene coverage
    max_gene_coverage = np.max(np.sum(final_matrix, axis=1))
    min_gene_coverage = np.min(np.sum(final_matrix, axis=1))
    avg_gene_coverage = np.mean(np.sum(final_matrix, axis=1))
    logging.info(f"Gene coverage: min {min_gene_coverage}, max {max_gene_coverage}, average {round(avg_gene_coverage, 1)}")

    #2 species coverage
    max_species_coverage = np.max(np.sum(final_matrix, axis=0))
    min_species_coverage = np.min(np.sum(final_matrix, axis=0))
    avg_species_coverage = np.mean(np.sum(final_matrix, axis=0))
    logging.info(f"Species coverage: min {min_species_coverage}, max {max_species_coverage}, average {round(avg_species_coverage, 1)}")

    #3 Save matrix for possible further analysis
    final_genes_names = [os.path.splitext(os.path.basename(i))[0] for i in final_genes]
    df = pd.DataFrame(final_matrix, index=final_genes_names, columns=species_names)
    df.to_csv(os.path.join(args.output_directory, '4_subsetted_clusters/final_binary_matrix.csv'))

    #4 save original matrix for comparison
    original_genes_names = [os.path.splitext(os.path.basename(i))[0] for i in all_cluster_files]
    df = pd.DataFrame(gene_presence_matrix, index=original_genes_names, columns=species_names)
    df.to_csv(os.path.join(args.output_directory, '4_subsetted_clusters/original_binary_matrix.csv'))


    ## Get sizes
    logging.info(f"Original matrix size: {asizeof.asizeof(gene_presence_matrix)/1000000} MB")
    logging.info(f"Final matrix size: {asizeof.asizeof(final_matrix)/1000000} MB")
    logging.info(f"temp matrix size: {asizeof.asizeof(cooccurrence_matrix)/1000000} MB")
    logging.info(f"Cooccurrence matrix size: {asizeof.asizeof(cooccurrence_matrix)/1000000} MB")
    logging.info(f"species names size: {asizeof.asizeof(species_names)/1000000} MB")
    logging.info(f"cluster files size: {asizeof.asizeof(all_cluster_files)/1000000} MB")

    #Finished :)
    logging.info("Finished :P")