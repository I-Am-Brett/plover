#!/usr/bin/env python3

from ortools.linear_solver import pywraplp
from ortools.sat.python import cp_model

from concurrent.futures import ThreadPoolExecutor, as_completed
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
    df = pd.read_csv(filename, header=None)
    #Save all of row 1 as the species names in a list
    species_names = df.iloc[0].tolist()
    # Delete the first entry of species_names as it is empty
    species_names.pop(0)
    #Delete the first row of the dataframe as it is the species names
    df = df.drop(df.index[0])
    # Save all of column 1 as the gene names in a list
    gene_names = df[df.columns[0]].tolist()
    df = df.drop(df.columns[0], axis=1)
    matrix = df.to_numpy()
    matrix = matrix.astype(bool)
    return matrix, gene_names, species_names

def solve_subsets(matrix, min_species, max_species, threads):
    # Create the model
    logging.info("Creating the solver")
    model = cp_model.CpModel()

    # Variables
    logging.info("Creating variables")
    x = {}
    y = {}
    z = {}
    for i in tqdm(range(matrix.shape[0]), desc = "By gene"):
        y[i] = model.NewBoolVar(f'y[{i}]')
        for k in range(matrix.shape[0]):
            z[i, k] = model.NewBoolVar(f'z[{i},{k}]')
        for j in range(matrix.shape[1]):
            x[i, j] = model.NewBoolVar(f'x[{i},{j}]')
    
    # Each gene must be covered by at least one subset
    logging.info("Creating gene coverage constraints")
    logging.info("Constraint #1) Each gene must be covered by at least one subset")
    for k in tqdm(range(matrix.shape[0]), desc = "By gene"):
        model.Add(sum(z[i, k] for i in range(matrix.shape[0])) >= 1)
    
    # Each subset must cover at least 3 genes
    logging.info("Constraint #2) Each subset must cover at least 3 genes")
    for i in tqdm(range(matrix.shape[0]), desc = "By gene"):
        model.Add(sum(z[i, k] for k in range(matrix.shape[0])) >= 3 * y[i])
    
    # Each subset must have at least min_species and at most max_species species
    logging.info(f"Constraint #3) Each subset must have at least {min_species} and at most {max_species} species")
    for i in tqdm(range(matrix.shape[0]), desc = "By gene"):
        model.Add(min_species * y[i] <= sum(x[i, j] for j in range(matrix.shape[1])))
        model.Add(sum(x[i, j] for j in range(matrix.shape[1])) <= max_species * y[i])

    # For a gene to be valid in a subset, it must be covered by at least 4 species
    logging.info("Constraint #4) For a gene to be valid in a subset, it must be covered by at least 4 species")
    species_covering_gene = {k: [j for j in range(matrix.shape[1]) if matrix[k, j] == 1] for k in range(matrix.shape[0])}
    for i in tqdm(range(matrix.shape[0]), desc="By gene"):
        for k in range(matrix.shape[0]):
            model.Add(sum(x[i, j] for j in species_covering_gene[k]) >= 4 * z[i, k])
    
    # Each species must be covered by at least one subset
    logging.info("Constraint #5) Each species must be covered by at least one subset")
    for j in tqdm(range(matrix.shape[1]), desc = "By species"):
        model.Add(sum(x[i, j] for i in range(matrix.shape[0])) >= 1)
    
    # The number of subsets should be at least double the number obtained by dividing the total species number by max_species
    min_subsets = (matrix.shape[1] // max_species) * 2
    logging.info(f"Constraint #6) The number of subsets should be at least {min_subsets}")
    model.Add(sum(y[i] for i in range(matrix.shape[0])) >= min_subsets)

    # Species must appear in at least min_representation subsets
    min_representation = min_subsets // 4
    logging.info(f"Constraint #7) Species must appear in at least {min_representation} subsets")
    for j in tqdm(range(matrix.shape[1]), desc = "By species"):  # For each species
        model.Add(sum(x[i, j] for i in range(matrix.shape[0])) >= min_representation)  # At least x subsets
    
    # Minimize the number of subsets used
    logging.info("Minimising number of subsets used")
    model.Minimize(sum(y[i] for i in tqdm(range(matrix.shape[0]), desc = "By gene")))

    logging.info("Solving")
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = threads
    solver.parameters.max_time_in_seconds = 20000
    status = solver.Solve(model)

    # Checking
    if status == cp_model.OPTIMAL or status == cp_model.FEASIBLE:
        logging.info(f'Number of subsets used: {solver.ObjectiveValue()}')
        subsets = []
        for i in range(matrix.shape[0]):
            if solver.BooleanValue(y[i]):
                logging.info(f'Subset {i} contains the following species:')
                subset = []
                for j in range(matrix.shape[1]):
                    if solver.BooleanValue(x[i, j]):
                        subset.append(j)
                subsets.append(subset)
                logging.info(f'Subset {i}: {subset}')
    else:
        logging.error('The problem does not have an optimal solution.')

    # Output the final subsets
    for i, subset in enumerate(subsets):
        print(f'Subset {i}: {["S" + str(s + 1) for s in subset]}')
    
    return subsets

def find_connected_components(subsets, matrix):
    graph = {}
    for idx, subset in enumerate(subsets):
        graph[idx] = set(subset)

    # Find connected components using BFS
    visited = set()
    components = []

    for idx in graph:
        if idx not in visited:
            queue = [idx]
            component = set()
            while queue:
                node = queue.pop(0)
                if node not in visited:
                    visited.add(node)
                    component.add(node)
                    for neighbor in graph:
                        if neighbor not in visited and graph[node].intersection(graph[neighbor]):
                            queue.append(neighbor)
            components.append(component)

    return components

    # Function to find disjoint sets
def find_disjoint_species(matrix, subsets):
    disjoint_species = set()
    for subset in subsets:
        for species in subset:
           is_disjoint = True
           for gene in range(matrix.shape[0]):
               if matrix[gene, species] == 1:
                    shared_species = [i for i in range(matrix.shape[1]) if matrix[gene, i] and i not in subset]
                    if shared_species:
                        is_disjoint = False
                        break
                    if is_disjoint:
                        disjoint_species.add(species)
    return disjoint_species

# Function to generate bridging subsets using ILP
def generate_bridging_subsets(subsets, disjoint_species, components, matrix, min_species, max_species, threads):
    remaining_species = set(range(matrix.shape[1])) - disjoint_species
    bridging_subsets = []

    for i in range(len(components) - 1):
        for j in range(i + 1, len(components)):
            comp_i = components[i]
            comp_j = components[j]
            comp_i_species = set().union(*(subsets[idx] for idx in comp_i))
            comp_j_species = set().union(*(subsets[idx] for idx in comp_j))
            potential_bridging_species = remaining_species & (comp_i_species | comp_j_species)
            
            if not potential_bridging_species:
                continue
            
            # Create a new ILP solver for bridging subsets
            bridge_solver = pywraplp.Solver.CreateSolver('SCIP')
            if not bridge_solver:
                logging.error('Bridge solver not found...')
                return []
            bridge_solver.EnableOutput()
            bridge_solver.SetNumThreads(threads)

            # Variables for bridging subsets
            bridge_x = {}
            bridge_y = bridge_solver.BoolVar('bridge_y')

            for j in potential_bridging_species:
                bridge_x[j] = bridge_solver.BoolVar(f'bridge_x[{j}]')

            # Constraints for bridging subsets
            bridge_solver.Add(bridge_solver.Sum(bridge_x[j] for j in potential_bridging_species) >= min_species)
            bridge_solver.Add(bridge_solver.Sum(bridge_x[j] for j in potential_bridging_species) <= max_species)

            # Ensure each gene is covered by at least 4 species in the bridging subset
            for k in tqdm(range(matrix.shape[0]), desc = "By genes"):
                gene_coverage_constraint = bridge_solver.Sum(bridge_x[j] for j in potential_bridging_species if matrix[k, j] == 1) >= 4 * bridge_y
                bridge_solver.Add(gene_coverage_constraint)

            # Ensure the bridging subset covers at least 3 genes
            gene_count_constraint = bridge_solver.Sum(1 for k in range(matrix.shape[0]) if bridge_solver.Sum(bridge_x[j] for j in potential_bridging_species if matrix[k, j] == 1) >= 4) >= 3
            bridge_solver.Add(gene_count_constraint)

            # Objective to maximize the number of species in the bridging subset
            bridge_solver.Maximize(bridge_solver.Sum(bridge_x[j] for j in potential_bridging_species))

            status = bridge_solver.Solve()

            if status == pywraplp.Solver.OPTIMAL:
                bridge_subset = [j for j in potential_bridging_species if bridge_x[j].solution_value() > 0]
                bridging_subsets.append(bridge_subset)
                logging.info(f"Bridging subset found: {bridge_subset}")
            else:
                logging.error('No optimal solution for bridging subsets.')
                logging.error(f"Solver status: {status}")

    return bridging_subsets

def copy_and_prune_trees(subsets, gene_names, output_directory):
    #Create output directory if it doesn't exist
    output_dir = os.path.join(output_directory, "9_subsets4")
    os.makedirs(output_dir, exist_ok=True)

    for subset_index, subset in enumerate(subsets):
        # Create a new tree for each subset
        subset_dir = os.path.join(output_dir, f"subset_{subset_index}")
        os.makedirs(subset_dir, exist_ok=True)

        families_file = os.path.join(subset_dir, f"{subset_index}_9_families_speciesrax.txt")
        with open(families_file, 'w') as f:
            f.write("[FAMILIES]\n")

            #Get species names for the subset from species_names
            subset_species = [species_names[i] for i in subset]

            for gene_index, gene in enumerate(gene_names):
                tree = Tree(os.path.join(args.output_directory, "8_gene_trees_lg_g", f"{gene}.faa.aln.contree"), format = 1)
                genes_to_keep = [leaf.name for leaf in tree if leaf.name.split('_')[0] in subset_species]

                if len(genes_to_keep) < 4:
                    logging.error(f"Gene {gene} has less than 4 species in subset {subset_index}")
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
    exit()
    # Identify disjoint species in the original matrix
    disjoint_species = find_disjoint_species(matrix, subsets)

    # Identify connected components to find disjoint subsets
    components = find_connected_components(subsets, matrix)

    # Generate bridging subsets if there are disjoint components
    if len(components) > 1:
        bridging_subsets = generate_bridging_subsets(subsets, disjoint_species, components, matrix, args.min_species, args.max_species, args.threads)
        subsets.extend(bridging_subsets)

    # Output the final subsets
    for i, subset in enumerate(subsets):
        print(f'Subset {i}: {["S" + str(s + 1) for s in subset]}')

    copy_and_prune_trees(subsets, gene_names, args.output_directory)
