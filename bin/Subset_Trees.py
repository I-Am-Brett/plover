#!/usr/bin/env python3

from ortools.linear_solver import pywraplp
from ortools.sat.python import cp_model
from concurrent.futures import ThreadPoolExecutor, as_completed
from concurrent.futures import ProcessPoolExecutor
from joblib import Parallel, delayed
import argparse
import logging
import datetime
import numpy as np
import pandas as pd
import os
import shutil
from ete3 import Tree
from tqdm import tqdm, utils
import time
from multiprocessing import Pool, cpu_count

def build_matrix_from_csv(filename):
    df = pd.read_csv(filename, header=None, low_memory=False)
    #Save all of row 1 as the species names in a list
    species_names = df.iloc[0].tolist()
    # Delete the first entry of species_names as it is empty
    species_names.pop(0)
    #Delete the first row of the dataframe as it is the species names
    df = df.drop(df.index[0])
    # Save all of column 1 as the gene names in a list
    gene_names = df[df.columns[0]].tolist()
    df = df.drop(df.columns[0], axis=1)
    # Replace 'true' and 'false' with boolean values
    df.replace({'True': True, 'False': False}, inplace=True)
    # Convert to numpy array
    matrix = df.to_numpy()

    return matrix, gene_names, species_names



def solve_subsets(matrix, min_species, max_species, threads):
    num_genes, num_species = len(matrix), len(matrix[0])
    model = cp_model.CpModel()

    # Decision variables: y[i] is 1 if subset i is used
    upper_bound = (num_species // max_species) * 6
    logging.info(f'Establishing concepts of {upper_bound} subsets')
    y = [model.NewBoolVar(f'y[{i}]') for i in tqdm(range(upper_bound))]
    
    # Decision variables: z[i][k] is 1 if gene k is in subset i
    logging.info(f'Establishing concepts of genes being in subsets')
    z = [[model.NewBoolVar(f'z[{i},{k}]') for k in range(num_genes)] for i in range(upper_bound)]
    
    # Decision variables: x[i][j] is 1 if species j is in subset i
    logging.info(f'Establishing concepts of species being in subsets')
    x = [[model.NewBoolVar(f'x[{i},{j}]') for j in range(num_species)] for i in range(upper_bound)]

    # Each gene must be covered by at least one subset
    logging.info("Constraint #1: each gene must be covered by at least one subset")
    for k in tqdm(range(num_genes)):
        model.Add(sum(z[i][k] for i in range(upper_bound)) >= 1)

    # Each subset must cover at least 3 genes
    logging.info("Constraint #2: Each subset must cover at least 3 genes")
    for i in tqdm(range(upper_bound)):
        model.Add(sum(z[i][k] for k in range(num_genes)) >= 3 * y[i])

    # Each subset must have at least min_species and at most max_species species
    logging.info(f"Constraint #3: Each subset must have at least {min_species} and at most {max_species} species")
    for i in tqdm(range(upper_bound)):
        model.Add(sum(x[i][j] for j in range(num_species)) >= min_species * y[i])
        model.Add(sum(x[i][j] for j in range(num_species)) <= max_species * y[i])

    # For a gene to be valid in a subset, it must be covered by at least 4 species
    logging.info("Constraint #4: For a gene to be valid in a subset, it must be covered by at least 4 species")
    species_covering_gene = {k: [j for j in range(num_species) if matrix[k][j] == 1] for k in range(num_genes)}
    for k in tqdm(range(num_genes)):
        species_covered = species_covering_gene[k]
        required_species_coverage = min(4, len(species_covered))
        for i in range(upper_bound):
            model.Add(sum(x[i][j] for j in species_covered) >= required_species_coverage * z[i][k])

    # Each species must be covered by at least three subsets
    logging.info("Constraint #5: Each species must be covered by at least three subsets")
    for j in tqdm(range(num_species)):
        model.Add(sum(x[i][j] for i in range(upper_bound)) >= 3)
    

    # Each subset must be the same size
    logging.info("Constraint #6: Each subset must be the same size")
    subset_sizes = [sum(x[i][j] for j in range(num_species)) for i in range(upper_bound)]
    for i in tqdm(range(1, upper_bound)):
        model.Add(subset_sizes[i] == subset_sizes[0])


    # Objective: Minimize the number of subsets used
    logging.info("Minimising number of subsets used")
    model.Minimize(sum(y[i] for i in tqdm(range(upper_bound))))

    # Solving
    logging.info("Solving")
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = threads
    status = solver.solve(model)

    print(f"Solver status: {status}")

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        logging.info(f'Number of subsets used: {solver.ObjectiveValue()}')
        result = []
        for i in range(upper_bound):
            if solver.BooleanValue(y[i]):
                logging.info(f'Subset {i} is used.')
                subset = [j for j in range(num_species) if solver.BooleanValue(x[i][j])]
                #logging.info(f'Subset {i}: {subset}')
                result.append(subset)
        return result
    else:
        logging.error('No solution found.')
        return None


def copy_and_prune_trees(subsets, gene_names, output_directory):
    #Create output directory if it doesn't exist
    output_dir = os.path.join(output_directory, "9_subsets")
    os.makedirs(output_dir, exist_ok=True)

    ### Only for HINN
    # output directory at this point is the 4th parent directory of the "original" output directory
    output_directory = "/".join(output_directory.split("/")[:-4])
    print(output_directory)
    ###

    for subset_index, subset in enumerate(tqdm(subsets)):
        # Create a new tree for each subset
        subset_dir = os.path.join(output_dir, f"subset_{subset_index}")
        os.makedirs(subset_dir, exist_ok=True)

        families_file = os.path.join(subset_dir, f"{subset_index}_9_families_speciesrax.txt")
        with open(families_file, 'w') as f:
            f.write("[FAMILIES]\n")

            #Get species names for the subset from species_names
            subset_species = [species_names[i] for i in subset]

            for gene_index, gene in enumerate(gene_names):
                tree_path = os.path.join(output_directory, "8_gene_trees_lg_g", f"{gene}.faa.aln.contree")
                if not os.path.exists(tree_path):
                    #logging.error(f"Tree {gene} does not exist")
                    continue
                tree = Tree(tree_path, format = 1)
                #Check if tree exists
                if tree is None:
                    #logging.error(f"Tree {gene} does not exist")
                    continue
                genes_to_keep = [leaf.name for leaf in tree if leaf.name.split('_')[0] in subset_species]

                if len(genes_to_keep) < 4:
                    continue
                tree.prune(genes_to_keep, preserve_branch_length = True)

                pruned_tree_path = os.path.join(subset_dir, f"{gene}.faa.aln.contree.pruned")
                tree.write(outfile = pruned_tree_path, format = 1)

                f.write(f"- family_{gene_index + 1}\n")
                f.write(f"starting_gene_tree = {pruned_tree_path}\n")


if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--matrix', help='fasta file locations', required=True)
    parent_parser.add_argument('--min-species', help='Do the set cover problem this many times, ensuring that, if possible, there is at least this many genes linking the entire set of genomes', type=int, default=4)
    parent_parser.add_argument('--max-species', help='Check for, and attempt to resolve, disjointed species groups this many times', type=int, default = 400)
    parent_parser.add_argument('--output-directory', help='where to save the results', required = True)
    parent_parser.add_argument('--threads', help='Number of threads to use', type=int, default=1)

    args = parent_parser.parse_args()

    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    logging.info(f"Reading matrix from {args.matrix}")
    matrix, gene_names, species_names = build_matrix_from_csv(args.matrix)

    # Solve a set cover problem to maximise species coverage across the subsets while minimising how many species subsets are chosen.
    subsets = solve_subsets(matrix, args.min_species, args.max_species, args.threads)

    # Identify disjoint species in the original matrix
    # disjoint_species = find_disjoint_species(matrix, subsets)

    # # Identify connected components to find disjoint subsets
    # components = find_connected_components(subsets, matrix)

    # # Generate bridging subsets if there are disjoint components
    # if len(components) > 1:
    #     bridging_subsets = generate_bridging_subsets(subsets, disjoint_species, components, matrix, args.min_species, args.max_species, args.threads)
    #     subsets.extend(bridging_subsets)
    # Output the final subsets
    # for i, subset in enumerate(subsets):
    #     print(f'Subset {i}: {["S" + str(s + 1) for s in subset]}')

    copy_and_prune_trees(subsets, gene_names, args.output_directory)
