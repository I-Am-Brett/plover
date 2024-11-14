#!/usr/bin/env python3

import argparse
import datetime
import logging
import numpy as np
import os
import pandas as pd
import re
from collections import defaultdict
from pympler import asizeof
from tqdm import tqdm, utils
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform

# Get a list of all the unique species names in the cluster files.
def get_species_names_list(all_cluster_files):
    species_names = set()
    pattern = re.compile(r'^>([^_]+)')
    for file in tqdm(all_cluster_files):
        with open(file, "r") as f:
            reader = f.read().splitlines()
            species_names.update({pattern.match(line).group(1) for line in reader if pattern.match(line)})
    return sorted(list(species_names))



#For every species name in each cluster file:
    #Check if the file is going to be excluded due to multiple copy genes (if it has more than 4 repeats for a single species)
    #Get index of species name in species_names list and index of gene in all_cluster_files list.
    #Set matching row/column in matrix to 1. 
#(Technically, the matrix itself does not have any indication for where the species names are, but the species_names list is ordered the same as the columns in the matrix, so the index of the species name in the list is the same as the column in the matrix. Same for the rows.)
def populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names, exclude_multiple_copy_genes):
    species_index_map = {name: i for i, name in enumerate(species_names)} # Map species names to indices
    pattern = re.compile(r'^>([^_]+)')

    for file in tqdm(all_cluster_files):
        gene_index = all_cluster_files.index(file)
        species_gene_counts = defaultdict(int)
        with open(file, "r") as f:
            reader = f.read().splitlines()
            for line in reader:
                if pattern.match(line):
                    species_gene_counts[pattern.match(line).group(1)] += 1
                    if exclude_multiple_copy_genes and max(species_gene_counts.values()) > 3:
                        break
            else:
                for species_name, count in species_gene_counts.items():
                    species_index = species_index_map.get(species_name)
                    gene_presence_matrix[gene_index][species_index] = 1
    
    return gene_presence_matrix



# Generate all possible species pairs, then subset for which pairs actually share genes, then determine memory limits
def get_matching_pairs(matrix, species, all_cluster_files):
    logging.info("Calculating which species pairs share genes")
    shared_genes_matrix = np.dot(matrix.T, matrix)
    logging.info("Finding valid species pairs")
    species_pairs = np.argwhere(shared_genes_matrix > 0)
    species_pairs = species_pairs[species_pairs[:, 0] < species_pairs[:, 1]]
    matching_pairs = [(pair[0], pair[1]) for pair in species_pairs]
    logging.info(f"Found {len(matching_pairs)} species pairs that share minimum one gene")

    #Calculate number of rows/columns allowed to be loaded at once using formula (r = (100)/(column_pairs / 1000000000)) Then subtract an extra 15% to be safe
    r1 = (100)/(len(matching_pairs) / 1000000000)
    r = min(int(r1) - int(r1 * 0.15), len(all_cluster_files))
    c1 = (100)/(len(all_cluster_files) / 1000000000)
    c = min(int(c1) - int(c1 * 0.15), len(matching_pairs))
    logging.info(f"To avoid using more than 100GB of memory on the cooccurrence matrix, able to load {r}/{len(all_cluster_files)} rows and all columns at once; and {c}/{len(matching_pairs)} columns and all rows at once")

    return matching_pairs, r, c



# Update the results matrix + zero out the chosen row in the gene presence matrix, so it can't be chosen again
def update_results_matrix(original_matrix, current_representation, pairs, row_index):
    chosen_row = original_matrix[row_index]
    pairwise_columns = []
    for column1, column2 in pairs:
        pairwise_columns.append(np.logical_and(chosen_row[column1], chosen_row[column2]))
    cooccurrence_matrix = np.column_stack(pairwise_columns)
    current_representation = np.add(current_representation, cooccurrence_matrix)
    original_matrix[row_index] = 0
    return original_matrix, current_representation



# Get underrepresented species pairs
def get_underrepresented_species_pairs(underrepresented_species_pairs, matching_pairs, gene_presence_matrix_bool, current_representation, chosen_rows):
    matching_rows_set = set()

    for underepresented_pair in tqdm(underrepresented_species_pairs[0]):
        col1, col2 = matching_pairs[underepresented_pair]
        matching_rows = np.where(np.logical_and(gene_presence_matrix_bool[:, col1], gene_presence_matrix_bool[:, col2]))[0]
        matching_rows_set.update(matching_rows)
    matching_rows_list = list(matching_rows_set)

    for row in tqdm(matching_rows_list):
        chosen_rows.append(row)
        gene_presence_matrix_bool, current_representation = update_results_matrix(gene_presence_matrix_bool, current_representation, matching_pairs, row)
    return chosen_rows, gene_presence_matrix_bool, current_representation



# Build the cooccurrence matrix for a subset of the columns, and get column totals (how many genes do the pairs share)
def build_column_cooccurrence_matrix(matrix, current_representation, pairs, min_covers, chunk_size):
    col_sums = np.zeros([len(pairs)], dtype=int)
    for start_chunk in tqdm(range(0, len(pairs), chunk_size)):
        end_chunk = min(start_chunk + chunk_size, len(pairs))
        pairs_chunk = pairs[start_chunk:end_chunk]
        cooccurrence_matrix = np.logical_and(matrix[:, [pair[0] for pair in pairs_chunk]], matrix[:, [pair[1] for pair in pairs_chunk]])
        col_sums[start_chunk:end_chunk] = np.sum(cooccurrence_matrix, axis=0)
    return col_sums



# Build the cooccurrence matrix for a subset of rows and get the row totals (how many pairs does the row connect)
def build_row_cooccurrence_matrix(matrix, current_representation, pairs, min_covers, chunk_size):
    all_scores = []
    needed_pairs = np.where(current_representation < min_covers)[1]
    pairs = [pairs[i] for i in needed_pairs]
    for start_chunk in tqdm(range(0, len(matrix), chunk_size)):
        end_chunk = min(start_chunk + chunk_size, len(matrix))
        matrix_chunk = matrix.copy()[start_chunk:end_chunk, :]
        cooccurrence_matrix = np.logical_and(matrix_chunk[:, [pair[0] for pair in pairs]], matrix_chunk[:, [pair[1] for pair in pairs]])
        chunk_scores = np.sum(cooccurrence_matrix, axis=1)
        all_scores.extend(chunk_scores)
    return all_scores



def get_genes(gene_presence_matrix, species_names, min_covers, all_cluster_files):
    # Get species pairs + figure out memory constraints
    gene_presence_matrix_bool = gene_presence_matrix.copy()
    matching_pairs, r, c = get_matching_pairs(gene_presence_matrix_bool, species_names, all_cluster_files)

    # Create empty results variables
    chosen_rows = []
    current_representation = np.zeros([1, len(matching_pairs)], dtype=int)
    
    # Start a loop going through all the columns to find the maximum coverage scores available for each species pair
    logging.info(f"Analysing maximum coverage scores available for each species pair")
    col_sums = build_column_cooccurrence_matrix(gene_presence_matrix_bool, current_representation, matching_pairs, min_covers, c,)
    
    # If there are any species pairs that will not reach the minimum cover, immediately add the genes that will cover them
    underrepresented_species_pairs = np.where(col_sums < min_covers)
    
    if len(underrepresented_species_pairs[0]) > 0:
        logging.info(f"Adding the gene/s shared by species pair/s that will not otherwise meet the minimum cover ({len(underrepresented_species_pairs[0])} pair/s)")
        current_representation = np.where(col_sums < min_covers, min_covers - col_sums, current_representation) # Lie and say "just need XYZ more genes before these pairs are done :) they're definitely at the minimum coverage :P"
        chosen_rows, gene_presence_matrix_bool, current_representation = get_underrepresented_species_pairs(underrepresented_species_pairs, matching_pairs, gene_presence_matrix_bool, current_representation, chosen_rows)
        logging.info(f"Added {len(chosen_rows)} genes to cover the underrepresented species pairs")
    
    # Establish a while loop to keep going until all species pairs have reached the minimum cover
    logging.info(f"Establishing a while loop to keep going until all species pairs have reached the minimum cover")
    i = 1
    while np.any(current_representation < min_covers):
        # Create a loop for each chunk of rows
        logging.info(f"Analysing the row chunks")
        all_scores = build_row_cooccurrence_matrix(gene_presence_matrix_bool, current_representation, matching_pairs, min_covers, r)
            
        if i == 1:
            # Select the min_covers biggest scores for the first iteration
            max_scores = np.argpartition(all_scores, -min_covers)[-min_covers:]
            max_scores = [score for score in max_scores if all_scores[score] > 0]
            chosen_rows.extend(max_scores)
            printable_scores = max_scores
            sum = 0
            for score in max_scores:
                gene_presence_matrix_copy, current_representation = update_results_matrix(gene_presence_matrix_bool, current_representation, matching_pairs, score)
                sum += all_scores[score]
            logging.info(f"Iteration {i}: chose {min_covers} genes (rows {printable_scores}) which cover {sum} species pairs; now {np.count_nonzero(current_representation >= min_covers)} species pairs have reached the minimum coverage ({min_covers}) using {len(chosen_rows)} genes")

        else:
            # Get the row with the biggest score and update the results
            max_score = np.argmax(all_scores)
            chosen_rows.append(max_score)
            gene_presence_matrix_copy, current_representation = update_results_matrix(gene_presence_matrix_bool, current_representation, matching_pairs, max_score)
            logging.info(f"Iteration {i}: chosen gene (row {max_score}) covers {all_scores[max_score]} species pair/s; now {np.count_nonzero(current_representation >= min_covers)} species pairs have reached the minimum coverage ({min_covers}) using {len(chosen_rows)} genes")
        
        i += 1

    return chosen_rows

def perform_single_linkage_clustering(matrix, species_names, min_covers):
    # Calculate the pairwise distances between species based on the shared genes
    int_matrix = matrix.astype(int)
    shared_genes = np.dot(int_matrix.T, int_matrix)
    max_shared_genes  = np.max(shared_genes)
    distances = max_shared_genes - shared_genes

    # Perform single linkage clustering
    condensed_distances = squareform(distances, checks = False)
    linked = linkage(condensed_distances, method='single')

    # Form flat clusters
    clusters = fcluster(linked, t=max_shared_genes - min_covers, criterion='distance')
    return clusters, shared_genes

def select_representative_species(clusters, shared_genes, species_names):
    cluster_dict = defaultdict(list)
    
    # Group species by clusters
    for idx, cluster_id in enumerate(clusters):
        cluster_dict[cluster_id].append(idx)

    representatives = []

    # Calculate the proportion of intra-cluster to inter-cluster shared genes
    for cluster_id, species_indices in cluster_dict.items():
        species_indices = np.array(species_indices)
        intra_cluster_shared = shared_genes[species_indices][:, species_indices].sum(axis=1) - np.diag(shared_genes[species_indices][:, species_indices])
        inter_cluster_shared = shared_genes[species_indices].sum(axis=1) - intra_cluster_shared

        proportions = np.divide(intra_cluster_shared, inter_cluster_shared, out=np.zeros_like(intra_cluster_shared, dtype=float), where=inter_cluster_shared != 0)
        
        best_species_idx = np.argmax(proportions)
        best_species = species_indices[best_species_idx]
        
        representatives.append((cluster_id, species_names[best_species]))
    
    return representatives

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--cluster-fasta-files', help='fasta file folder location', required=True)
    parent_parser.add_argument('--min-covers', help='Do the set cover problem this many times, ensuring that, if possible, there is at least this many genes linking the entire set of genomes', type=int, required=True)
    parent_parser.add_argument('--output-directory', help='where to save the results', default = "")
    parent_parser.add_argument('--exclude-multiple-copy-genes', help='Whether to include multiple copy genes (False), or only use single copy genes (True)', default = False)

    args = parent_parser.parse_args()

    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in clusters from clusters directory
    fasta_path = args.cluster_fasta_files
    all_cluster_files = [os.path.join(fasta_path, file) for file in os.listdir(fasta_path) if file.endswith(".faa")]
    all_cluster_files = sorted(all_cluster_files)
    logging.info(f"Found {len(all_cluster_files)} cluster files")

    #Build the matrix using species names (columns) and gene groups (rows) 
    logging.info(f"Building list of unique species names from cluster files")
    species_names = get_species_names_list(all_cluster_files)
    logging.info(f"Found {len(species_names)} species")

    logging.info(f"Building empty gene presence matrix")
    gene_presence_matrix = np.zeros([len(all_cluster_files), len(species_names)], dtype=bool)
    logging.info(f"Empty matrix has {gene_presence_matrix.shape[0]} rows (genes) and {gene_presence_matrix.shape[1]} columns (species)")

    logging.info(f"Populating gene presence matrix")
    gene_presence_matrix = populate_gene_presence_matrix(all_cluster_files, gene_presence_matrix, species_names, args.exclude_multiple_copy_genes)

    # Analyse matrix to find the genes that cover the most species pairs
    logging.info(f"Analysing matrix to find the fewest genes to cover the most species pairs")
    chosen_rows = get_genes(gene_presence_matrix, species_names, args.min_covers, all_cluster_files)
    logging.info(f"{len(chosen_rows)} genes have been chosen to cover the species pairs, with each pair having (where possible) a minimum of {args.min_covers} genes linking them together")

    final_matrix = gene_presence_matrix[chosen_rows]

    # Create output directory
    output_directory = os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis')
    os.makedirs(output_directory, exist_ok=True)

    # Do single linkage clustering
    clusters, shared_genes = perform_single_linkage_clustering(final_matrix, species_names, args.min_covers)
    cluster_df = pd.DataFrame({'Species': species_names, 'Cluster': clusters})
    cluster_df.to_csv(os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis/clusters.csv'), index=False)

    representatives = select_representative_species(clusters, shared_genes, species_names)
    representative_df = pd.DataFrame(representatives, columns=['Cluster', 'Representative'])
    representative_df.to_csv(os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis/representatives.csv'), index=False)

    # Convert the indices of the genes to use to the actual gene names
    final_genes = [all_cluster_files[i] for i in chosen_rows]
    nucleome_genes = [os.path.splitext(i)[0] + '_nucleotide.fna' for i in final_genes]
    # Create a second list where everything is the exact same but instead of .faa, it is .fna
    with open(os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis/orthology_clusters_subset'), 'w') as file:
        for gene in final_genes:
            file.write(gene + '\n')
        for n_gene in nucleome_genes:
            file.write(n_gene + '\n')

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
    df.to_csv(os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis/final_binary_matrix.csv'))

    #4 save original matrix for comparison
    original_genes_names = [os.path.splitext(os.path.basename(i))[0] for i in all_cluster_files]
    df = pd.DataFrame(gene_presence_matrix, index=original_genes_names, columns=species_names)
    df.to_csv(os.path.join(args.output_directory, '4_reduce_count_of_genes_for_analysis/original_binary_matrix.csv'))


    ## Get sizes
    logging.info(f"Original matrix size: {asizeof.asizeof(gene_presence_matrix)/1000000} MB")
    logging.info(f"Final matrix size: {asizeof.asizeof(final_matrix)/1000000} MB")
    logging.info(f"species names size: {asizeof.asizeof(species_names)/1000000} MB")
    logging.info(f"cluster files size: {asizeof.asizeof(all_cluster_files)/1000000} MB")

    #Finished :)
    logging.info("Finished :P")