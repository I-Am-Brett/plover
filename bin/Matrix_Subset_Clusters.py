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
def populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names):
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
    
    with ThreadPoolExecutor(max_workers = 10) as executor:
        list(tqdm(executor.map(process_file, all_cluster_files), bar_format="\033[94m"+ get_custom_prefix() + "\033[0m: {bar}|\033[94m{n_fmt}/{total_fmt} {percentage:3.0f}% [{elapsed} {rate_fmt}{postfix}]", total = len(all_cluster_files)))
        
    return gene_presence_matrix


# Greedy algorithm to select genes that cover the most species
def greedy_cluster(matrix, members, min_covers):
    rows_to_use_indices = []
    for i in range(min_covers):

        modified_gene_presence_matrix = matrix.copy()

        # Eliminate genes that have already been selected by making them all 0 (in the modified matrix only, not the original matrix)
        for row_index in rows_to_use_indices:
            modified_gene_presence_matrix[row_index] = 0
        
        # Check if all the genes shared from {ABC} have been used or not?
        # I.e.: it's nice to say "we'll get 500 genes of each species", but if there's one species that only shared 2 genes total, it needs to be excluded from the "keep looping till 500 genes whoo!!" system once its personal limit is reached otherwise it loops forever...
        modified_gene_presence_matrix = np.delete(modified_gene_presence_matrix, np.where(np.sum(modified_gene_presence_matrix, axis = 0) == 0), axis = 1)

        target = modified_gene_presence_matrix.shape[1]
        if target == 0:
            break
        score = 0
        best_row = None
        logging.info(f"Iteration {i+1}/{min_covers}: Finding genes that cover the most {members}. Target is to cover {target} {members}")

        # While not all species are covered, keep adding the gene that covers the most species to the list of genes to use
        while score < target:

            # Remove the species that have been selected from the modified matrix, as we want to focus on covering the other species now
            if best_row is not None:
                modified_gene_presence_matrix = np.delete(modified_gene_presence_matrix, np.where(modified_gene_presence_matrix[best_row] == 1), axis=1)
            
            # Get the gene that covers the most species (Get sum of each row using new matrix variable, and retrieve the row with the biggest sum (in the event of multiple rows having maxed values, it will pick the first one))
            if members == "species":
                best_row = np.argmax(np.sum(modified_gene_presence_matrix, axis=1))
            else:
                best_row = np.argmax(np.sum(modified_gene_presence_matrix, axis = 1) - (1.5 * np.std(modified_gene_presence_matrix, axis = 1)))
            
            score = score + np.count_nonzero(modified_gene_presence_matrix[best_row])
            logging.info(f"Iteration {i+1}/{min_covers}: The selected gene (row {best_row}) covers {np.sum(modified_gene_presence_matrix[best_row])} {members}; total score is now {score}, {target - score} short of target {target}")
            rows_to_use_indices.append(best_row)
    return rows_to_use_indices



# Identify disjointed groups (isolated islands of species with no shared genes with the outsiders)
# For each column, find each row that has a 1 in it. For each of these matching rows... add the coumn indices of columns that have a 1 in the matching row to a set.
# This will build up a massive set of coverages.... it shows what groupings there are without duplicates. I.E.: {species 1 species 2 species 3} {species 4 species 5 species 6} {species 3 species 4} shows that species 3/4 are bridges for 1&2 + 5&6
# Also to reduce redundancy, and save some memory, delete rows after they've been analysed.
# XYZ Note to self: Will need to explain this better somehow...
def identify_disjointed_groups(matrix):
    big_set = set()
    for i in range(np.shape(matrix)[1]):
        small_set = set()
        for row in np.where(matrix[:,i] == 1)[0]:
            for column in np.where(matrix[row] == 1)[0]:
                small_set.add(column)
        matrix = np.delete(matrix, np.where(matrix[:,i] == 1)[0], axis=0)
        if not len(small_set) == 0:
            big_set.add(frozenset(small_set))
    logging.info(f"First look at gene groupings: {len(big_set)} gene groups found.")

    # Merge sets that have overlapping elements... I.E.: end up with only disjointed sets (isolated islands of species with no shared genes with the outsiders)
    merged_sets = []
    for i in range(5):
        while big_set:
            current_set = big_set.pop()
            merged = False
            for i, merged_set in enumerate(merged_sets):
                if not current_set.isdisjoint(merged_set):
                    merged_sets[i] |= current_set
                    merged = True
                    break
            if not merged:
                merged_sets.append(current_set)
    return merged_sets


def identify_bridges(disjointed_groups, matrix):
    # Create "coloured matrix" (need to explain this better)
    # Create a dictionary to map column indices to their corresponding group labels
    column_groups = {}
    for i, group in enumerate(disjointed_groups):
        for column in group:
            column_groups[column] = i + 1  # Assign a unique label to each group

    # Create a copy of the OG gene presence matrix, but instead of just zeros and ones, it will have zeroes for no genes, and group labels for genes that are in the column group (on the disjointed islands of species with no shared genes with the outsiders)
    group_matrix = matrix.copy()
    for column in range(group_matrix.shape[1]):
        if column in column_groups:
            # Assign group label only to cells containing a value of 1 in the original matrix
            group_matrix[np.where(group_matrix[:, column] == 1)[0], column] = column_groups[column]

    # Now find rows that have different group labels in them, and add them to a list of rows to keep.
    rows_for_bridges = []
    for row in range(group_matrix.shape[0]):
        if len(np.unique(group_matrix[row, :])) >2:
            rows_for_bridges.append(row)

    #Create a subsetted matrix where columns are the island groups and rows are the gene bridges  
    bridge_matrix = np.zeros((len(rows_for_bridges), len(disjointed_groups)), dtype = float)
    print(f"bridge matrix is {len(rows_for_bridges)} x {len(disjointed_groups)}")
    for i, row in tqdm(enumerate(rows_for_bridges), bar_format="\033[94m"+ get_custom_prefix() + "\033[0m: {bar}|\033[94m{n_fmt}/{total_fmt} {percentage:3.0f}% [{elapsed} {rate_fmt}{postfix}]", total = len(rows_for_bridges)):
        for j, group in enumerate(disjointed_groups):
            covered_species_count = sum(1 for column, group_label in column_groups.items() if group_matrix[row, column] == group_label and group_label == j+1)
            total_species_count = sum(1 for column, group_label in column_groups.items() if group_label == j+1)
            bridge_matrix[i][j] = covered_species_count/total_species_count
    print(f"bridge matrix is {len(rows_for_bridges)} x {len(disjointed_groups)}")

    bridges_to_use = greedy_cluster(bridge_matrix, "groups", 10)  #No idea why I decided on 10

    # Map the indices from the condensed matrix back to the original matrix
    bridges_to_use = [rows_for_bridges[idx] for idx in bridges_to_use]

    return bridges_to_use

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    #parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--quiet', help='only output errors', action="store_true")
    parent_parser.add_argument('--cluster-fasta-files', help='fasta file locations', required=True)
    parent_parser.add_argument('--min-covers', help='Do the set cover problem this many times, ensuring that, if possible, there is at least this many genes linking the entire set of genomes', type=int, required=True)
    parent_parser.add_argument('--disjoint-iterations', help='Check for, and attempt to resolve, disjointed species groups this many times', type=int, default = 1)
    parent_parser.add_argument('--output-directory', help='where to save the results', default = "")
    parent_parser.add_argument('--threads', help='how many threads to use during initial file reading and species list building', type=int, default = 1)
    parent_parser.add_argument('--exclude-multiple-copy-genes', help='Whether to include multiple copy genes (False), or only use single copy genes (True)', default = False)

    args = parent_parser.parse_args()

    # Setup logging
    #if args.debug:
    #    loglevel = logging.DEBUG
    #elif args.quiet:
    #    loglevel = logging.ERROR
    #else:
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
    #print(np.shape(gene_presence_matrix))

    logging.info(f"Populating gene presence matrix")
    gene_presence_matrix = populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names)
    #print(gene_presence_matrix)

    # Create a list of row indices that will be used for coverage 
    chosen_genes = greedy_cluster(gene_presence_matrix, "species", args.min_covers)

    # Get matrix with just chosen genes
    final_matrix = gene_presence_matrix[chosen_genes]
    
    # Find possible disjointed groups of species
    logging.info(f"Assessing coverage of species")
    for i in range(args.disjoint_iterations):
        disjointed_groups = identify_disjointed_groups(final_matrix)

        # Find bridges between disjointed species groups if they exist
        if len(disjointed_groups) > 1:
            logging.info(f"Disjointed sets of gene groupings (isolated islands of species with no shared genes with those of other islands): {disjointed_groups}")
            logging.info(f"Attempting to bridge disjointed groups of species")
            bridges_to_use = identify_bridges(disjointed_groups, gene_presence_matrix)
            chosen_genes = chosen_genes + bridges_to_use
        else:
            logging.info(f"No disjointed groups of species found")

    final_matrix = gene_presence_matrix[chosen_genes]

    # Convert the indices of the genes to use to the actual gene names
    final_genes = [all_cluster_files[i] for i in chosen_genes]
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
    logging.info(f"species names size: {asizeof.asizeof(species_names)/1000000} MB")
    logging.info(f"cluster files size: {asizeof.asizeof(all_cluster_files)/1000000} MB")

    #Finished :)
    logging.info("Finished :P")