#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import datetime
import os
import re
import logging
import pandas as pd
import numpy as np
from tqdm import tqdm, utils
from collections import defaultdict
from scipy.sparse import csr_matrix

# Set up logging format (yyyy/mm/dd hh:mm:ss {AM/PM} {level}: {message})
def setup_logging():
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

# Custom tqdm wrapper so that the loading bars have the same prefix as the log messages 
def logging_tqdm(iterable, desc="Processing", **kwargs):
    #Custom tqdm wrapper for logging with consistent formatting.
    logger = logging.getLogger()
    handler = logger.handlers[0]
    formatter = handler.formatter

    # Create a custom log record with the correct timestamp
    log_record = logging.LogRecord(name="", level=logging.INFO, pathname="", lineno=0, msg="", args=None, exc_info=None)
    log_time = formatter.formatTime(log_record, datefmt='%Y/%m/%d %I:%M:%S %p')  # Match your date format

    # Create the tqdm description
    log_message = f"{log_time} INFO: {desc}"
    return tqdm(iterable, desc=log_message, **kwargs)

# Read in the orthology file and create a binary matrix of gene presence/absence in species
def make_initial_matrix(gene_dataframe, fasta_files, multi_copy):
    # Read the fasta files and update 1. a dictionary of genes (files) with the species in each gene, and 2, a dictionary of species with the genes they contain
    gene_dict = defaultdict(list)
    gene_count = defaultdict(int)
    species_set = set()
    multi_copy_genes = set()

    # Open the orthology_cluster.tsv file (tab-separated, col1 = gene name (fasta file name) and col2 = species name)
    # Delete any genes that are not in the fasta files list (these have already been filtered out)
    # Loop through the remaining rows and add the gene/species to the gene_dict and species_dict
    gene_dataframe[0] = gene_dataframe[0].astype(str)
    gene_dataframe = gene_dataframe[gene_dataframe[0].isin(fasta_files)]
    for gene, species in logging_tqdm(gene_dataframe.itertuples(index=False), total=len(gene_dataframe), desc='Mapping species to gene clusters'):
        gene_count[gene] += 1
        species_name = species.split('_')[0]
        if species_name in gene_dict[gene]:
            multi_copy_genes.add(gene)
        gene_dict[gene].append(species_name)
        species_set.add(species_name)

    #Delete any genes that are in the multi_copy_genes set
    if multi_copy == "False":
        for gene in multi_copy_genes:
            del gene_dict[gene]
        logging.info(f"Removed {len(multi_copy_genes)} multi-copy genes from the matrix")
    
    # In the gene_dict, delete any genes that have 6 * total number of species, genes. (I.e.: if there are 100 species, delete any gene family that has 600 or more genes)
    total_species = len(species_set)
    to_remove = []
    for gene_family, count in gene_count.items():
        if count >= (6 * total_species):
            to_remove.append(gene_family)
    for gene_family in to_remove:
        del gene_dict[gene_family]

    # Delete any gene families with 3 or fewer genes
    to_remove = []
    for gene_family, count in gene_count.items():
        if count <= 3:
            to_remove.append(gene_family)
    for gene_family in to_remove:
        del gene_dict[gene_family]


    # Create a list of all species and a list of all genes
    species = list(species_set)
    genes = list(gene_dict.keys())
    species.sort()
    genes.sort()

    # Create an empty numpy binary matrix to store the presence/absence of genes in species
    logging.info(f'Creating gene presence/absence matrix with {len(genes)} genes and {len(species)} species')
    og_matrix = np.zeros((len(genes), len(species)), dtype=bool)

    # Fill the matrix with the presence/absence of genes in species
    for i, gene in enumerate(logging_tqdm(genes, desc='Filling matrix')):
        for s1 in gene_dict[gene]:
            j = species.index(s1)
            og_matrix[i, j] = 1

    return og_matrix, species, genes


# Create a cooccurrence matrix to identify which pairs to not include in the set cover problem (they will never meet the minimum cover requirement)
def get_matching_pairs(tmp_matrix, coverage_threshold):
    logging.info("Creating cooccurrence matrix")
    sparse_matrix = csr_matrix(tmp_matrix, dtype=int) # Convert the matrix to a sparse matrix for speed
    sparse_matrix_t = sparse_matrix.T # Premake the transpose (sometimes it gets cranky doing it on the fly if it's a big matrix)
    tmp_matrix = sparse_matrix_t @ sparse_matrix # Create the pairwise matrix (transpose * itself)
    shared_gene_matrix = tmp_matrix.toarray().astype(int) # Convert back to numpy for easier manipulation

    logging.info(f"I. Identifying species pairs that share at least one gene, but do not meet the minimum cover requirement ({coverage_threshold})")
    underrepresented_species = np.argwhere((shared_gene_matrix > 0) & (shared_gene_matrix < coverage_threshold))
    underrepresented_species = underrepresented_species[underrepresented_species[:, 0] != underrepresented_species[:, 1]] # Get rid of self-self pairs
    underrepresented_species = np.sort(underrepresented_species, axis=1) # sort the pairs so that [i, j] and [j, i] are in the same order (only [i, j] will be kept)
    underrepresented_species = pd.DataFrame(underrepresented_species).drop_duplicates().values # Get rid of any duplicate pairs ... pandas is faster than numpy for this
    underrepresented_species = np.array(underrepresented_species) # Convert back to a numpy array
    logging.info(f"I. Found {len(underrepresented_species)} species pairs that share at least one gene, but do not meet the minimum cover requirement ({coverage_threshold})")

    logging.info(f"II. Identifying species pairs that share at least ({coverage_threshold}) gene/s")
    matching_pairs = np.argwhere(shared_gene_matrix >= coverage_threshold)
    matching_pairs = matching_pairs[matching_pairs[:, 0] != matching_pairs[:, 1]]
    matching_pairs = np.sort(matching_pairs, axis=1) 
    matching_pairs = pd.DataFrame(matching_pairs).drop_duplicates().values 
    matching_pairs = np.array(matching_pairs)
    logging.info(f"II. Found {len(matching_pairs)} species pairs that share at least ({coverage_threshold}) gene/s")
    
    return matching_pairs, underrepresented_species


# Avoid using more than max_memory GB of memory (user-configurable via --max-mem)
# Fomula for memory usage: (num_pairs * num_genes)/1,000,000,000
# (1 bool cell in numpy = 1 byte ... bytes to GB = byte/1,000,000,000)
# Formula to calculate the number of cols/rows to be loaded at once: (max memory * 1,000,000,000)/(other variable)
# We'll also just add a 10% buffer to the max memory to account for any other memory usage
# If the number of cols/rows we can safely load is more than the number of cols/rows, we'll just load the entire matrix
def assess_memory_constraints(num_pairs, num_genes, max_memory):
    if num_pairs == 0 or num_genes == 0:
        r_lim = 0
        c_lim = 0
    else:
        byte_to_gb_conversion = 1000000000
        r = (max_memory*byte_to_gb_conversion)/(num_pairs)
        r_lim = int(min((r-(r*0.1)), num_genes))
        c = (max_memory*byte_to_gb_conversion)/(num_genes)
        c_lim = int(min((c-(c*0.1)), num_pairs))
    return r_lim, c_lim


# Update the cooccurrence matrix with the new genes to be added
def update_cooccurrence_matrix(tmp_matrix, selected_genes, cooccurrence_matrix, pair_indices, matching_pairs, iteration_counter):
    filtered_tmp_matrix = tmp_matrix[selected_genes] # filter the matrix to only include the genes to be added
    filtered_sparse_matrix = csr_matrix(filtered_tmp_matrix, dtype=int) # convert the filtered matrix to a sparse matrix for speed
    filtered_sparse_matrix_t = filtered_sparse_matrix.T # pre-make the transpose of the filtered matrix 
    filtered_pairwise_matrix = filtered_sparse_matrix_t @ filtered_sparse_matrix # create the pairwise matrix
    filtered_pairwise_matrix = filtered_pairwise_matrix.tocoo() # convert the pairwise matrix to a COO matrix for faster access

    rows = filtered_pairwise_matrix.row
    cols = filtered_pairwise_matrix.col
    data = filtered_pairwise_matrix.data
    pair_tuples = list(zip(rows, cols))
    pair_indices_array = np.array([pair_indices.get(pair, -1) for pair in pair_tuples])

    # If pair_indices_array is empty, return the cooccurrence matrix as is
    if len(pair_indices_array) != 0:
        logging.info(f"Iteration {iteration_counter} - Updating the cooccurrence-tracking matrix with the new genes to be added")
        valid_mask = pair_indices_array >= 0
        valid_indices = pair_indices_array[valid_mask]
        valid_data = data[valid_mask]
        np.add.at(cooccurrence_matrix[0], valid_indices, valid_data)
    return cooccurrence_matrix


# For all the pairs that will never meet the minimum cover requirement, just add all their shared genes to the matrix
def update_underrepresented_species(underrepresented_species, tmp_matrix, chosen_genes, current_representation, matching_pairs, c_lim, pair_indices, iteration_counter):
    genes_to_add = set()
    species_to_genes = defaultdict(set)

    # Create a dictionary of species to genes
    for col in range(tmp_matrix.shape[1]):
        species_to_genes[col] = set(np.where(tmp_matrix[:, col])[0])
    
    # Add all the shared genes between the species pairs to the matrix
    for i, j in logging_tqdm(underrepresented_species, desc='Identifying genes to add for species pairs that will never meet the minimum cover requirement'):
        genes_to_add.update(species_to_genes[i].intersection(species_to_genes[j]))
    genes_to_add = list(genes_to_add)
    logging.info(f"Adding {len(genes_to_add)} genes to the matrix for species pairs that will never meet the minimum cover requirement")
    # Save the underrepresented species pairs to a file for reference
    with open(f"{args.output_directory}/underrepresented_species_pairs.txt", 'w') as f:
        for i, j in underrepresented_species:
            species_i_name = species[i]
            species_j_name = species[j]
            f.write(f"{species_i_name},{species_j_name}\n")

    current_representation = update_cooccurrence_matrix(tmp_matrix, genes_to_add, current_representation, pair_indices, matching_pairs, iteration_counter)
    
    chosen_genes.extend(list(genes_to_add))
    return chosen_genes, current_representation


# Update the gene list and matrix to exclude the genes that have already been chosen
def update_gene_variables(tmp_matrix, chosen_genes, gene_list, iteration_counter):
    logging.info(f"Iteration {iteration_counter} - Updating the gene list and matrix to exclude the genes that have already been chosen (can take a few minutes if many genes chosen)")
    chosen_genes = []
    return tmp_matrix, chosen_genes, gene_list


# Assess the rows of the matrix to determine which gene will cover the most species
def assess_rows(current_representation, min_covers, r_lim, pairs, iteration_counter, tmp_matrix, hello_sparse_matrix):
    logging.info(f"Iteration {iteration_counter} - Identifying the rows that provide the most coverage")
    scores = []

    # Get the indices of the pairs that still need to be covered
    needed_pairs = np.where(current_representation < min_covers)[1]
    pairs = [pairs[i] for i in needed_pairs]
    pair_indices_i = np.array([pair[0] for pair in pairs])
    pair_indices_j = np.array([pair[1] for pair in pairs])

    logging.info(f"Iteration {iteration_counter} - Assessing gene coverage for {len(pairs)} species pairs left to cover")
    for start_chunk in range(0, hello_sparse_matrix.shape[0], r_lim):
        end_chunk = min(start_chunk + r_lim, hello_sparse_matrix.shape[0])
        chunk = hello_sparse_matrix[start_chunk:end_chunk, :]
        # Compute pairwise logical AND directly in sparse format
        col_0 = chunk[:, pair_indices_i]
        col_1 = chunk[:, pair_indices_j]
        cooccurrence_matrix = col_0.multiply(col_1)
        chunk_scores = cooccurrence_matrix.sum(axis=1).A1  # .A1 converts sparse result to a flat 1D array
        scores.extend(chunk_scores)
    return scores


# Run the set cover algorithm to identify the genes that will cover the most species
def get_genes(og_matrix, species, min_covers, gene_list, max_memory):
    iteration_counter = 0
    matrix_copy = og_matrix.copy()
    sparse_og_matrix = csr_matrix(matrix_copy, dtype=int)

    # Identify species pairs that share at least one gene
    matching_pairs, underrepresented_species = get_matching_pairs(matrix_copy, min_covers)
    logging.info(f"Found {len(matching_pairs)+len(underrepresented_species)} species pairs with at least one gene in common")

    # Avoid using more than 100GB of memory while loading the pairwise cooccurrence matrix
    logging.info("Assessing memory logistics and constraints in how much data can be loaded at once")
    r_lim, c_lim = assess_memory_constraints(len(matching_pairs), len(gene_list), max_memory)
    logging.info(f"When loading all rows, able to safely load {c_lim}/{len(matching_pairs)} columns at once")
    logging.info(f"When loading all columns, able to safely load {r_lim}/{len(gene_list)} rows at once")

    chosen_genes = []
    current_representation = np.zeros([1, len(matching_pairs)], dtype=int)
    pair_indices = {tuple(pair): idx for idx, pair in enumerate(logging_tqdm(matching_pairs, desc='Precomputing a dictionary of matching pair indices for faster lookups'))}

    logging.info("Analysing species pairs that will never meet the minimum cover requirement")
    chosen_genes, current_representation = update_underrepresented_species(underrepresented_species, matrix_copy, chosen_genes, current_representation, matching_pairs, c_lim, pair_indices, iteration_counter)
    chosen_gene_names = [gene_list[i] for i in chosen_genes]
    matrix_copy = np.delete(matrix_copy, chosen_genes, axis=0)
    bretts_sparse_matrix = csr_matrix(matrix_copy, dtype=int)
    previous_genes = []

    while np.any(current_representation < min_covers):
        matrix_copy, chosen_genes, gene_list = update_gene_variables(matrix_copy, chosen_genes, gene_list, iteration_counter)
        #sparse_og_matrix = csr_matrix(matrix_copy, dtype=int)
        iteration_counter += 1
        logging.info(f"Iteration {iteration_counter} - Starting set cover iteration")
        all_scores = assess_rows(current_representation, min_covers, r_lim, matching_pairs, iteration_counter, matrix_copy, bretts_sparse_matrix)
        for previous_gene in previous_genes:
            all_scores[previous_gene] = 0 # Remove any genes that have already been chosen
        if iteration_counter == 1:
            all_scores = np.asarray(all_scores)

            # how many genes can we actually pick?
            k = min(min_covers, all_scores.size)

            # if nothing left with nonzero coverage, you can’t progress
            if k == 0 or np.max(all_scores) <= 0:
                logging.warning(
                    f"Iteration {iteration_counter}: no remaining genes with >0 coverage; "
                    f"cannot reach min_covers={min_covers} for remaining pairs."
                )
                break

            max_scores = np.argpartition(all_scores, -k)[-k:]
            max_scores = [i for i in max_scores if all_scores[i] > 0]
            chosen_genes.extend(max_scores)
            previous_genes.extend(max_scores)
        else:
            max_score = np.argmax(all_scores)
            chosen_genes.append(max_score)
            previous_genes.append(max_score)
        chosen_gene_names.extend([gene_list[i] for i in chosen_genes])
        current_representation = update_cooccurrence_matrix(matrix_copy, chosen_genes, current_representation, pair_indices, matching_pairs, iteration_counter)
        #matrix_copy = np.delete(matrix_copy, chosen_genes, axis=0)
        logging.info(f"Iteration {iteration_counter} - Selected {len(chosen_genes)} gene/s {[gene_list[i] for i in chosen_genes]}")
    logging.info(f"Finished set cover algorithm with {len(chosen_genes)} genes")
    return chosen_gene_names


def write_outputs(genes_to_use_final, og_matrix, species, genes, reduce_output_directory, output_directory):
    logging.info(f"Creating the chosen gene nucleome + proteome lists")
    final_gene_proteomes = [gene for gene in genes_to_use_final]

    logging.info(f"Saving the final gene list")
    final_genes_list = os.path.join(reduce_output_directory, "orthology_clusters_subset")
    with open(final_genes_list, 'w') as f:
        for gene in final_gene_proteomes:
            f.write(f"{gene}\n")

    # Save the final gene matrix as a csv. Let species be the columns and genes be the rows. Use True/Fasle for presence/absence. Use the final gene list to filter the matrix. Include the species names as the column names and the gene names as the row names.
    logging.info("Saving the final binary matrix")
    final_gene_matrix = og_matrix[sorted([genes.index(gene) for gene in genes_to_use_final]), :]
    final_gene_matrix_pd = pd.DataFrame(final_gene_matrix, index=genes_to_use_final, columns=species)
    final_data_with_headers = np.vstack([
        [""] + final_gene_matrix_pd.columns.tolist(),
        np.column_stack([final_gene_matrix_pd.index, final_gene_matrix_pd.values])
    ])
    np.savetxt(os.path.join(reduce_output_directory, "final_binary_matrix.csv"), final_data_with_headers, delimiter=",", fmt="%s")

    # Also save the original matrix as a csv for comparison
    logging.info("Saving the original binary matrix")
    original_gene_matrix = pd.DataFrame(og_matrix, index=genes, columns=species)
    original_data_with_headers = np.vstack([
        [""] + original_gene_matrix.columns.tolist(),
        np.column_stack([original_gene_matrix.index, original_gene_matrix.values])
    ])
    np.savetxt(os.path.join(reduce_output_directory, "original_binary_matrix.csv"), original_data_with_headers, delimiter=",", fmt="%s")

    return final_gene_matrix


# MAIN
if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--cluster-file', help='orthology file location', required=True)
    parent_parser.add_argument('--min-covers', help='Do the set cover problem this many times, ensuring that, if possible, there is at least this many genes linking the entire set of genomes', type=int, required=True)
    parent_parser.add_argument('--output-directory', help='where to save the results', default = "")
    parent_parser.add_argument('--max-mem', help='maximum amount of RAM (in GB) to use when loading the pairwise cooccurrence matrix', type=float, default=100)
    parent_parser.add_argument('--multi-copy', help='if true, will not remove multi-copy genes from the matrix', required=True, choices=["True", "False"])
    parent_parser.add_argument('--hosts', help='hosts file', required=False)
    parent_parser.add_argument('--markers', help='markers file', required=False)
    args = parent_parser.parse_args()

    setup_logging()

    # Ensure the output directory exists before anything writes into it (get_genes writes
    # underrepresented_species_pairs.txt here, before write_outputs runs).
    if args.output_directory:
        os.makedirs(args.output_directory, exist_ok=True)

    # Read in the gene clusters
    logging.info('Reading in gene clusters')
    cluster_file = pd.read_csv(args.cluster_file, sep='\t', header=None)
    fasta_files = cluster_file[0].unique()
    fasta_files = [str(fasta_file) for fasta_file in fasta_files]
    fasta_files.sort()
    logging.info(f'Found {len(fasta_files)} fasta files in the cluster directory')
    
    # Make the initial matrix
    og_matrix, species, genes = make_initial_matrix(cluster_file, fasta_files, args.multi_copy)

    # If there is a hosts file, read it and get the basename (without extension) of each host' file (newline)
    if args.hosts and os.path.exists(args.hosts):
        hosts = []
        with open(args.hosts, 'r') as f:
            hosts = [os.path.basename(line.strip()).split('.')[0] for line in f if line.strip()]
        # For each host, check if it in the species list. If it IS, then add it to a "valid_hosts" list
        valid_hosts = [host for host in hosts if host in species]
        # Identify any genes in the matrix where the ONLY species with that gene are in the valid_hosts list
        if valid_hosts:
            logging.info(f"Identified {len(valid_hosts)} valid hosts from the hosts file")
            valid_host_genes = [i for i, gene in enumerate(genes) if all(species[j] in valid_hosts for j in np.where(og_matrix[i])[0])]
            
            # Delete ALL genes that ARE in the valid_host_genes list from the matrix and the genes list
            og_matrix = np.delete(og_matrix, valid_host_genes, axis=0)
            for gene_index in sorted(valid_host_genes, reverse=True):
                del genes[gene_index]
    
        # If there is a markers file, read it and get the basename (without extension) of each host' file (newline)
    if args.markers and os.path.exists(args.markers):
        markers = []
        with open(args.markers, 'r') as f:
            markers = [os.path.basename(line.strip()).split('.')[0] for line in f if line.strip()]

        # Filter for marker species that are in the actual species list
        valid_markers = [marker for marker in markers if marker in species]

        if valid_markers:
            logging.info(f"Removing marker species: {valid_markers}")

            # Get the indices of marker species in the species list
            marker_indices = [i for i, s in enumerate(species) if s in valid_markers]

            # Drop those columns from the matrix
            og_matrix = np.delete(og_matrix, marker_indices, axis=1)

            # Drop those species from the species list
            species = [s for i, s in enumerate(species) if i not in marker_indices]

    logging.info(f"Starting set cover problem with {args.min_covers} minimum covers")
    genes_to_use_final = get_genes(og_matrix, species, args.min_covers, genes, args.max_mem)
    genes_to_use_final = list(set(genes_to_use_final))
    genes_to_use_final.sort()

    # Create the output directory if it doesn't exist
    reduce_output_directory = os.path.join(args.output_directory, "4_reduce_gene_families")
    os.makedirs(reduce_output_directory, exist_ok=True)

    final_matrix = write_outputs(genes_to_use_final, og_matrix, species, genes, reduce_output_directory, args.output_directory)
    logging.info("Finished :P")