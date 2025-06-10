#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import os 
import argparse
import pandas as pd
from tqdm import tqdm
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade
from collections import defaultdict
import copy
import logging
import datetime
from ete3 import Tree

def generate_taxonomy_df(taxonomy_file, tree_file):
    """
    Generate a taxonomy DataFrame from a taxonomy file and a tree file.
    """

    taxonomy_df = pd.read_csv(taxonomy_file, low_memory=False)
    tree = Phylo.read(tree_file, 'newick')
    leaf_names = [clade.name for clade in tree.get_terminals()]

    if 'ID' not in taxonomy_df.columns:
        raise ValueError("taxonomy_df must have an 'ID' column.")

    present_df = taxonomy_df[taxonomy_df['ID'].isin(leaf_names)].copy()

    missing_leaves = set(leaf_names) - set(present_df['ID'].tolist())
    if missing_leaves:
        # Build a “fallback” DataFrame where every taxonomic rank is 'Unknown'
        taxonomy_cols = [c for c in taxonomy_df.columns if c != 'ID']
        rows = []
        for leaf in sorted(missing_leaves):
            row = {col: 'Unknown' for col in taxonomy_cols}
            row['ID'] = leaf
            rows.append(row)
        fallback_df = pd.DataFrame(rows, columns=['ID'] + taxonomy_cols)
        taxonomy_df = pd.concat([present_df, fallback_df], ignore_index=True)
    else:
        taxonomy_df = present_df

    # It’s now guaranteed that every leaf in the tree has a row in taxonomy_df
    return taxonomy_df, tree

    species=[]
    for clade in tree.get_terminals():
        species.append(clade.name)
    taxonomy_df = taxonomy_df[taxonomy_df['ID'].isin(species)]

    return taxonomy_df, tree

def test_monophyly(taxonomy_df, tree, monophyletic_results, all_groups, non_monophyletic_groups, monophyletic_groups):
    """
    Test the monophyly of the tree based on the taxonomy DataFrame.
    """
    
    # Loop through each taxonomic level
    for level in tqdm(['Realm_or_Domain', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'], desc="Determining monophyly"):
        # Identify the IDs at this taxonomic level which have a "taxonomic value" of "Unknown"
        unknown_ids = taxonomy_df[taxonomy_df[level] == 'Unknown']['ID'].tolist()
        # Get the unique values at the taxonomic level
        unique_values = taxonomy_df[level].unique()
        unique_values = [value for value in unique_values if value != 'Unknown']
        all_groups[level] = unique_values
        
        # Loop through each unique value
        desc_string = f'Looping through {len(unique_values)} taxonomic group/s in the tree at rank {level}'
        for value in tqdm(unique_values, desc=desc_string, leave=False):
            group_species = taxonomy_df[taxonomy_df[level] == value]['ID'].tolist()
            common_ancestor = tree.common_ancestor(group_species)
            descendant_species = [clade.name for clade in common_ancestor.get_terminals()]

            # Identify any "descendant species" that have an "unknown" value at this taxonomic level and remove them as they are not informative
            descendant_species = [species for species in descendant_species if species not in unknown_ids]

            if set(group_species) == set(descendant_species):
                monophyletic_results[level].append([value, "Monophyletic"])
                monophyletic_groups[level].append(value)
            else:
                non_monophyletic_groups[level].append(value)
    return monophyletic_results, all_groups, non_monophyletic_groups, monophyletic_groups

def trace_to_mrca(tree, taxonomic_group_name, taxonomic_group_members):
    """
    Trace the lineages of all members of a taxonomic group to their MRCA (most recent common ancestor).
    Returns a set of lineage paths and the MRCA.
    """

    terminal_leaves = [tree.find_any(name=species) for species in taxonomic_group_members]
    mrca = tree.common_ancestor(terminal_leaves)
    lineage_path = set()
    for terminal_leaf in terminal_leaves:
        path_to_terminal = tree.get_path(terminal_leaf)
        path_to_mrca = tree.get_path(mrca)
        path_from_mrca = path_to_terminal[len(path_to_mrca):]
        path_from_mrca = [node.name for node in path_from_mrca]
        lineage_path.update(path_from_mrca)

    return [lineage_path, mrca]

def test_polyphyly(tree, taxonomy_df, monophyletic_results, all_groups, non_monophyletic_groups):
    """
    Test the para-/poly- phyly of the tree based on the taxonomy DataFrame.
    """

    # Rename internal nodes to have a numerically increasing name, except for the root and the leaves (makes it easier to trace paths)
    nodes_to_rename = [node for node in tree.get_nonterminals() if len(node.clades) > 0]
    for i, node in enumerate(nodes_to_rename):
        node.name = str(i)
    
    for level, non_mono_groups in tqdm(non_monophyletic_groups.items(), desc="Scrutinising paraphyletic vs polyphyletic"):
        current_level_all_groups = all_groups[level]
        traced_paths = {group: trace_to_mrca(tree, group, group_members) for group, group_members in tqdm({group: taxonomy_df[taxonomy_df[level] == group]['ID'].tolist() for group in current_level_all_groups}.items(), desc=f"Tracing paths to MRCA at {level}", leave=False)}
        all_mrcas = [path[1] for path in traced_paths.values()]

        for group in tqdm(non_mono_groups, desc=f"Comparing lineage ancestry at {level}", leave=False):
            group_path = traced_paths[group][0]
            intersections = []
            intersections = [other_group for other_group, other_group_path in traced_paths.items() if other_group != group and not group_path.isdisjoint(other_group_path[0])]
            if len(intersections) > 0:
                monophyletic_results[level].append([group, "Polyphyletic"])
            else:
                monophyletic_results[level].append([group, "Paraphyletic"])
    
    return monophyletic_results

def save_monophyletic_results(monophyletic_results, output_file_summary, output_file_details):
    """
    Save the monophyletic results to a summary and details file.
    """
    
    with open(output_file_summary, 'w') as f1, open(output_file_details, 'w') as f2:
        f1.write("Taxonomic Level\tMonophyletic Groups\tParaphyletic Groups\tPolyphyletic Groups\tTotal Groups\n")

        for level in tqdm(monophyletic_results, desc="Writing outputs"):
            monophyletic_groups = 0
            paraphyletic_groups = 0
            polyphyletic_groups = 0
            total_groups = len(monophyletic_results[level])

            for group in monophyletic_results[level]:
                f2.write(f"{level}\t{group[0]}\t{group[1]}\n")
                if group[1] == "Monophyletic":
                    monophyletic_groups += 1
                elif group[1] == "Paraphyletic":
                    paraphyletic_groups += 1
                else:
                    polyphyletic_groups += 1

            f1.write(f"{level}\t{monophyletic_groups}\t{paraphyletic_groups}\t{polyphyletic_groups}\t{total_groups}\n")

def embed_annotations(tree_path, taxonomy_df):
    """
    Attach exactly one NHX comment to each leaf, listing 
    Realm_or_Domain→Species in taxonomic order. 
    """

    # 1) Load a Newick or Nexus tree
    t = Tree(tree_path, format=1)  # format=1 lets it parse NHX

    # 2) For each leaf, stick a `.add_features()` dictionary on it
    for leaf in t.iter_leaves():
        # Suppose leaf.name matches your taxonomy_df row
        # and taxonomy_df has columns: Realm_or_Domain, Kingdom, …
        row = taxonomy_df.loc[taxonomy_df['ID'] == leaf.name].iloc[0]
        leaf.add_features(
            Realm_or_Domain=row['Realm_or_Domain'],
            Kingdom=row['Kingdom'],
            Phylum=row['Phylum'],
            Class=row['Class'],
            Order=row['Order'],
            Family=row['Family'],
            Genus=row['Genus'],
            Species=row['Species']
        )
        # Print the leaf with its features
        feature_str = ", ".join(f"{rank}={getattr(leaf, rank)}" for rank in ['Realm_or_Domain', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'])
        logging.info(f"{leaf.name}: {feature_str}")



    return t

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Estimate the monophyleticity of a tree")
    parser.add_argument("--species-tree", type=str, required=True, help="Path to the tree file")
    parser.add_argument("--known-taxonomy", type=str, required=True, help="Path to the taxonomy file")
    parser.add_argument("--output-tree", type=str, required=True, help="Path to the output tree (taxonomy embedded nexus-format)")
    parser.add_argument("--output-test-results", type=str, required=True, help="Path to the output test results (dir path)")
    args = parser.parse_args()
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Load the taxonomy file and the tree file
    logging.info("Loading the taxonomy and tree files")
    taxonomy_df, tree = generate_taxonomy_df(args.known_taxonomy, args.species_tree)

    # Prepare monophyletic dictionaries
    logging.info("Preparing monophyletic dictionaries")
    monophyletic_results = defaultdict(list)
    all_groups = defaultdict(list)
    monophyletic_groups = defaultdict(list)
    non_monophyletic_groups = defaultdict(list)

    # Test the monophyly of the tree
    logging.info("Testing monophyly of the tree")
    monophyletic_results, all_groups, non_monophyletic_groups, monophyletic_groups = test_monophyly(taxonomy_df, tree, monophyletic_results, all_groups, non_monophyletic_groups, monophyletic_groups)

    # Test the para-/poly- phyly of the tree
    logging.info("Testing para-/poly- phyly of the tree")
    monophyletic_results = test_polyphyly(tree, taxonomy_df, monophyletic_results, all_groups, non_monophyletic_groups)

    # Save the monophyletic results to file
    logging.info("Saving monophyletic results to file")
    output_file_summary = os.path.join(args.output_test_results, 'monophyletic_summary.csv')
    output_file_details = os.path.join(args.output_test_results, 'monophyletic_details.csv')
    save_monophyletic_results(monophyletic_results, output_file_summary, output_file_details)

    # Embed annotations into the tree
    logging.info("Embedding annotations into the tree")
    annotated_tree = embed_annotations(args.species_tree, taxonomy_df)
    annotated_tree.write(outfile=args.output_tree, format=3, features=['Realm_or_Domain', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'])  # format=1 for NHX
    #Phylo.write(annotated_tree, args.output_tree, 'nexus')

    logging.info(f"All done :P")





















# def generate_tax_df(taxonomy_file, tree):
#     # Read the taxonomy file, which has 9 columns with headers, ID, Realm/Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species
#     taxonomy_df = pd.read_csv(taxonomy_file, sep='\t', low_memory=False)

#     # Read the tree file
#     tree = Phylo.read(args.tree, 'newick')

#     # Create a list of all the species in the tree
#     species = []
#     for clade in tree.get_terminals():
#         species.append(clade.name)

#     # Subset the dataframe to only include the species in the tree to speed up the process
#     taxonomy_df = taxonomy_df[taxonomy_df['ID'].isin(species)]
    
#     return taxonomy_df, tree

# def test_monophyly(taxonomy_df, tree_file, monophyleticity, all_groups, non_monophyletic_groups, monophyletic_groups):
#     # Loop through each taxonomic level
#     for level in tqdm(['Realm_n_Domain', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'], desc="Determining monophyleticity"):
#         # Identify the IDs at this taxonomic level which have a "taxonomic value" of "Unknown"
#         unknown_ids = taxonomy_df[taxonomy_df[level] == 'Unknown']['ID'].tolist()
#         # Get the unique values at the taxonomic level
#         unique_values = taxonomy_df[level].unique()
#         unique_values = [value for value in unique_values if value != 'Unknown']
#         all_groups[level] = unique_values
#         # Create a dictionary to store the species at each taxonomic level

#         # Loop through each unique value
#         desc_string = f'Looping through {len(unique_values)} taxonomic group/s in the tree at rank {level}'
#         for value in tqdm(unique_values, desc=desc_string, leave=False):
#             group_species = taxonomy_df[taxonomy_df[level] == value]['ID'].tolist()
#             common_ancestor = tree_file.common_ancestor(group_species)
#             descendant_species = [clade.name for clade in common_ancestor.get_terminals()]

#             # Identify any "descendant species" that have an "unknown" value at this taxonomic level and remove them as they are not informative
#             descendant_species = [species for species in descendant_species if species not in unknown_ids]

#             if set(group_species) == set(descendant_species):
#                 monophyleticity[level].append([value, "Monophyletic"])
#                 monophyletic_groups[level].append(value)
#             else:
#                 non_monophyletic_groups[level].append(value)
        
#     return monophyleticity, all_groups, non_monophyletic_groups, monophyletic_groups

# # Trace the lineages of all members of a taxonomic group to their MRCA (most recent common ancestor)
# # Because Phylo doesn't do "trace to MRCA", we need to trace from root to leaf, and then from leaf to MRCA, and then get rid of the difference
# def trace_to_mrca(tree, taxonomic_group_name, taxonomic_group_members):
#     terminal_leaves = [tree.find_any(name=species) for species in taxonomic_group_members]
#     mrca = tree.common_ancestor(terminal_leaves)
#     lineage_path = set()
#     for terminal_leaf in terminal_leaves:
#         path_to_terminal = tree.get_path(terminal_leaf)
#         path_to_mrca = tree.get_path(mrca)
#         path_from_mrca = path_to_terminal[len(path_to_mrca):]
#         # Edit the path to remove only the names of the nodes
#         path_from_mrca = [node.name for node in path_from_mrca]
#         lineage_path.update(path_from_mrca)
#     return [lineage_path, mrca]


# def test_polyphyly(tree, taxonomy_df, monophyleticity, all_groups, non_monophyletic_groups):
#     # Loop through each taxa level that returned at least one non-monophyletic group
#     # For each level: create a dictionary storing the "path" to the MRCA of each group
#     # Loop through each non-monophyletic group and identify whether their path to MRCA intersects with any other group
#     # If it does, then the groups are not paraphyletic, they are polyphyletic

#     # Edit the tree so that every node has a numerically increasing name, except for the root and the leaves
#     # 1. Identify how many nodes are in the tree (excluding the leaves and the root)
#     # 2. Iterate through these nodes and assign them a name
#     nodes_to_rename = [node for node in tree.get_nonterminals() if len(node.clades) > 0]
#     for i, node in enumerate(nodes_to_rename):
#         node.name = str(i)

#     potential_polyphyletic_groups = defaultdict(list)
#     aggressive_polyphyletic_groups = []

#     for level, non_mono_groups in tqdm(non_monophyletic_groups.items(), desc="Scrutinising paraphyletic vs polyphyletic"):
#         current_level_all_groups = all_groups[level]
#         traced_paths = {group: trace_to_mrca(tree, group, group_members) for group, group_members in tqdm({group: taxonomy_df[taxonomy_df[level] == group]['ID'].tolist() for group in current_level_all_groups}.items(), desc=f"Tracing paths to MRCA at {level}", leave=False)}
#         all_MRCA = [path[1] for path in traced_paths.values()]

#         for group in tqdm(non_mono_groups, desc=f"Comparing lineage ancestry at {level}", leave=False):
#             group_path = traced_paths[group][0]

#             intersections = []
#             intersections = [other_group for other_group, other_group_path in traced_paths.items() if other_group != group and not group_path.isdisjoint(other_group_path[0])]
#             if len(intersections) > 0:
#                 # Check if the intersection is another groups' MRCA
#                 mrca_intersections = [other_group for other_group in intersections if traced_paths[other_group][1] in all_MRCA]
#                 # Remove own MRCA from the list of intersections
#                 mrca_intersections = [other_group for other_group in mrca_intersections if other_group != group]
#                 if len(mrca_intersections) > 0:
#                     monophyleticity[level].append([group, "Polyphyletic (Aggressive)"])
#                     aggressive_polyphyletic_groups.append(group)
#                 else:
#                     potential_polyphyletic_groups[level].append(group)
#             else:
#                 monophyleticity[level].append([group, "Paraphyletic"])

#     for level, potential_polyphyletic_group in tqdm(potential_polyphyletic_groups.items(), desc="Checking for collateral polyphyly"):
#         for group in tqdm(potential_polyphyletic_group, desc=f"Checking for collateral polyphyly at {level}", leave=False):
#             if group not in aggressive_polyphyletic_groups:
#                 monophyleticity[level].append([group, "Polyphyletic (Collateral)"])
    
#     return monophyleticity

# def save_results(monophyleticity, file1, file2):
#     with open(file1, 'w') as f1, open(file2, 'w') as f2:
#         f1.write("Taxonomic Level\tMonophyletic Groups\tParaphyletic Groups\tPolyphyletic (Aggressive) Groups\tPolyphyletic (Collateral) Groups\tTotal Groups\n")
#         for level in tqdm(monophyleticity, desc="Writing outputs"):
#             monophyletic_groups = 0
#             paraphyletic_groups = 0
#             polyphyletic_a_groups = 0
#             polyphyletic_c_groups = 0
#             total_groups = len(monophyleticity[level])
#             for group in monophyleticity[level]:
#                 f2.write(f"{level}\t{group[0]}\t{group[1]}\n")
#                 if group[1] == "Monophyletic":
#                     monophyletic_groups += 1
#                 elif group[1] == "Paraphyletic":
#                     paraphyletic_groups += 1
#                 elif group[1] == "Polyphyletic (Aggressive)":
#                     polyphyletic_a_groups += 1
#                 else:
#                     polyphyletic_c_groups += 1
#             f1.write(f"{level}\t{monophyletic_groups}\t{paraphyletic_groups}\t{polyphyletic_a_groups}\t{polyphyletic_c_groups}\t{total_groups}\n")

# if __name__ == '__main__':
#     parser = argparse.ArgumentParser(description="Estimate the monophyleticity of a tree")
#     parser.add_argument("--species-tree", type=str, required=True, help="Path to the tree file")
#     parser.add_argument("--known-taxonomy", type=str, required=True, help="Path to the taxonomy file")
#     parser.add_argument("--output-tree", type=str, required=True, help="Path to the output tree (taxonomy embedded nexus-format)")
#     parser.add_argument("--output_test_results", type=str, required=True, help="Path to the output test results (dir path)")
#     args = parser.parse_args()

#     # Load the taxonomy file and the tree file
#     taxonomy_df, tree = generate_tax_df(args.tax, args.tree)

#     # Create a dictionary to store the monophyleticity of each taxonomic level
#     monophyleticity = defaultdict(list)
#     all_groups = defaultdict(list)
#     non_monophyletic_groups = defaultdict(list)
#     monophyletic_groups = defaultdict(list)

#     # Test the monophyly of the tree
#     monophyleticity, all_groups, non_monophyletic_groups, monophyletic_groups = test_monophyly(taxonomy_df, tree, monophyleticity, all_groups, non_monophyletic_groups, monophyletic_groups)

#     # Test the polyphyly of the tree
#     monophyleticity = test_polyphyly(tree, taxonomy_df, monophyleticity, all_groups, non_monophyletic_groups)

#     # Save the results
#     save_results(monophyleticity, args.output, args.output.replace('.tsv', '_details.tsv'))