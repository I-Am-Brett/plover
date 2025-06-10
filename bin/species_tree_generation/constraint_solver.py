#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import pandas as pd
import numpy as np
import os
import logging
from tqdm import tqdm
from ortools.sat.python import cp_model
import itertools
import networkx as nx

def find_minimal_connected_reps(social_butterflies, presence_df, genes_list, species_list):
    """
    social_butterflies: list of the 4 forced medoid species
    presence_df: DataFrame indexed by gene, columns by species, values 0/1
    genes_list: list of all genes (rows of presence_df)
    species_list: list of all species
    """
    medoids = list(social_butterflies.values())  # your 4 forced reps
    extras = [s for s in species_list if s not in medoids]

    # Try adding k extras, starting at k=0,1,2...
    for k in tqdm(range(0, len(extras) + 1), desc="Trying combinations of extras"):
        for combo in itertools.combinations(extras, k):
            reps = medoids + list(combo)

            # 1) which genes are valid?
            valid_genes = [
                g for g in genes_list
                if sum(presence_df.at[g, s] for s in reps) >= 4
            ]
            if not valid_genes:
                continue

            # 2) build the undirected graph on reps
            G = nx.Graph()
            G.add_nodes_from(reps)
            for i, j in itertools.combinations(reps, 2):
                # edge if they share any valid gene
                if any(presence_df.at[g, i] and presence_df.at[g, j] for g in valid_genes):
                    G.add_edge(i, j)

            # 3) is it connected?
            if nx.is_connected(G):
                return reps

    # if nothing found (shouldn't happen if you know a solution exists)
    raise RuntimeError("Could not find any connected set of reps — check your inputs")

def solve_for_reps(jaccard_matrix, gene_matrix, clusters_dict, genes_list):
    species_list = sorted({s for cl in clusters_dict.values() for s in cl})
    num_species = len(species_list)

    # -------------------------------------------------------------------------------
    # Convert jaccard_matrix and gene_matrix to dataframes for easier access
    # -------------------------------------------------------------------------------
    jaccard_df = pd.DataFrame(
        jaccard_matrix,
        index=species_list,
        columns=species_list
    )

    presence_df = pd.DataFrame(
        gene_matrix,
        index=genes_list,
        columns=species_list
    )

    # ----------------------------------------------------------
    # Identify the "social butterfly" species of each cluster
    # ----------------------------------------------------------

    social_butterflies = {}

    for cluster_name, members in tqdm(clusters_dict.items(), desc="Identifying social butterflies"):
        if len(members) < 3:
            social_butterflies[cluster_name] = members[0]
            continue

        # Create a submatrix for the current cluster
        sub = jaccard_df.loc[members, members]
        avg_distances = {}
        for s in members:
            total = sub.loc[s, members].sum()
            avg = total / (len(members) - 1)
            avg_distances[s] = avg
        
        social_butterflies[cluster_name] = min(avg_distances, key=lambda sp: avg_distances[sp])
        print(f"Social butterfly for cluster {cluster_name}: {social_butterflies[cluster_name]}")

    best_reps = find_minimal_connected_reps(
        social_butterflies,
        presence_df,
        genes_list,
        species_list
    )
    logging.info(f"Found minimal connected reps (size {len(best_reps)}): {best_reps}")
    return best_reps