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
import logging
from make_gene_matrix import make_matrix
import re
from itertools import product

def determine_tree_type(input_folder):
    """
    Determine the type of tree (small or large) based on the species count file.
    """

    species_count_file = os.path.join(args.input_folder, 'species_count.txt')
    with open(species_count_file, 'r') as f:
        species_count = int(f.read().strip())
    if species_count >= 1500:
        tree_type = 'large'
    elif species_count >= 4:
        tree_type = 'small'
    else:
        logging.info("Species count is too low, exiting.")
        exit(0)

    return tree_type

def open_species_tree(active_input_folder, tree_type, full_tree):
    """
    Open the species tree based on the tree type (small or large).
    """

    if tree_type == "small":
        tree_file = os.path.join(active_input_folder, 'speciesrax', 'species_trees', 'species_tree_quartet_support.newick')
    else:
        if full_tree:
            tree_file = os.path.join(active_input_folder, 'speciesrax', 'final_tree_with_support', 'species_trees', 'species_tree_quartet_support.newick')
        else:
            tree_file = os.path.join(active_input_folder, 'final_species_tree.nwk')
    tree = ete3.Tree(tree_file, format=1)
    return tree

def one_by_one_support(input, tree_type, output_csv):
    """
    For each taxon‐removed tree, compute the RF distance between:
      - full_tree pruned to all but that taxon
      - the coalesced tree missing that taxon
    Normalize by maxRF to get a 0…1 rogueness metric.
    """
    # 1) Load the full tree
    full_tree = open_species_tree(os.path.join(input, 'taxa_sampling', 'full'), tree_type, full_tree=True)
    results = []

    # 2) Loop over each taxon folder
    for sub in tqdm(sorted(os.listdir(os.path.join(input, 'taxa_sampling'))), desc="Processing taxa"):
        subpath = os.path.join(input, 'taxa_sampling', sub)
        if not os.path.isdir(subpath) or sub == "full":
            continue  #

        # 3) Load the coalesced tree with that taxon already removed
        removed_tree = open_species_tree(subpath, tree_type, full_tree=False)

        # 4) Prune that taxon out of a copy of the full tree
        pruned_full = full_tree.copy()
        leaves_to_keep = [leaf.name for leaf in pruned_full.get_leaves() if leaf.name != sub]
        pruned_full.prune(leaves_to_keep, preserve_branch_length=True)

        # 5) Compute Robinson–Foulds distance (unrooted)
        rf, max_rf, *_ = pruned_full.robinson_foulds(removed_tree, unrooted_trees=True)
        rogue_score = rf / max_rf if max_rf else 0.0

        results.append((sub, rf, max_rf, rogue_score))

    # 6) Write out CSV
    with open(output_csv, "w") as out:
        out.write("taxon,rf_distance,max_rf,rogue_metric\n")
        for taxon, rf, max_rf, score in results:
            out.write(f"{taxon},{rf},{max_rf},{score:.4f}\n")

    logging.info(f"All done! Rogue metrics saved to {output_csv}")

    # return results as a dataframe
    return pd.DataFrame(results, columns=["taxon", "rf_distance", "max_rf", "rogue_metric"]).drop(columns=["rf_distance", "max_rf"])

def set_internal_node_names(tree):
    """
    Set internal node names of a phylogenetic tree
    """

    counter = 1
    for node in tree.traverse("preorder"):
        if not node.is_leaf():
            node.name = f"Clade_{counter}"
            counter += 1
    
    return tree

def clade_connectivity(gene_df, tree):
    results = []

    # 1) for every internal node...
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            continue

        # 2) get the two sides of the split
        left_leaves  = {l.name for l in node.get_children()[0].get_leaves()}
        right_leaves = {l.name for l in node.get_children()[1].get_leaves()}
        all_leaves   = left_leaves | right_leaves

        # 3) extract the submatrix
        submat = gene_df.loc[:, list(all_leaves)]

        # 4) find uniting genes
        left_sum  = submat[list(left_leaves)].sum(axis=1)
        right_sum = submat[list(right_leaves)].sum(axis=1)
        uniting   = submat.index[(left_sum > 0) & (right_sum > 0)]
        n_genes   = len(uniting)

        # 5) find connected species
        has_uniting = (submat.loc[uniting] == 1).any(axis=0)
        n_species   = int(has_uniting.sum())

        # 6) save the metrics
        results.append({
            "node":       node.name or node.get_leaf_names(),
            "n_species":  n_species,
            "n_genes":    n_genes
        })

    return pd.DataFrame(results)

def extract_species(label):
    return label.split("_")[0]

def get_clades(species_tree):
    """
    Return a list of (node_name, descendant_species_set) for every internal node
    except those that are trivial (size 1) or the whole tree.
    """
    all_sp = {extract_species(l.name) for l in species_tree.get_leaves()}
    clades = []
    for node in species_tree.traverse("postorder"):
        if node.is_leaf():
            continue
        desc = {extract_species(l.name) for l in node.get_leaves()}
        if len(desc) > 1:
            name = node.name if node.name else f"node_{node.get_distance(species_tree)}"
            clades.append((name, desc))
    return clades

def rf_based_gcf(sp_tree, gene_trees_file):
    # load species tree once
    clades = get_clades(sp_tree)

    # prepare accumulator
    rf_vals = {name: [] for name, _ in clades}

    with open(gene_trees_file) as fh:
        for line in tqdm(fh, desc="Processing gene trees"):
            newick = line.strip()
            if not newick:
                continue
            gt = ete3.Tree(newick, format=1)

            # bucket leaves by species
            leaves_by_sp = defaultdict(list)
            for leaf in gt.get_leaves():
                leaves_by_sp[extract_species(leaf.name)].append(leaf.name)

            for name, desc_sp in clades:
                present = desc_sp & set(leaves_by_sp.keys())
                # need at least two species to compute RF
                if len(present) < 2:
                    continue

                # build all “fake” trees: one copy per species
                combos = product(*(leaves_by_sp[sp] for sp in present))
                for combo in combos:
                    # prune a copy of each tree to exactly this set of leaves
                    gsub = gt.copy()
                    gsub.prune(combo, preserve_branch_length=False)
                    for leaf in gsub.get_leaves():
                        leaf.name = extract_species(leaf.name)

                    ssub = sp_tree.copy()
                    ssub.prune(present, preserve_branch_length=False)

                    # robinson_foulds returns a tuple of >=2 entries
                    rf_info = ssub.robinson_foulds(gsub, unrooted_trees=True)
                    rf, max_rf = rf_info[:2]  # first two are RF distance and max RF

                    # normalize to [0,1]
                    rf_norm = rf / max_rf if max_rf else 0.0
                    rf_vals[name].append(rf_norm)

    # compute the mean RF per clade
    gcf_scores = {}
    for name, vals in rf_vals.items():
        if not vals:
            gcf_scores[name] = float("nan")
        else:
            gcf_scores[name] = sum(vals) / len(vals)

    gcf_df = pd.DataFrame.from_dict(gcf_scores, orient='index', columns=['gcf_support'])

    return gcf_df


def nhx_to_nexus(newick: str) -> str:
    """
    Convert ETE3’s NHX comments [&&NHXkey1=val1:key2=val2]
    into simple comments [key1=val1,key2=val2] (no ampersand).
    """
    def repl(m):
        body = m.group(1)
        tags = body.split(":")
        return "[" + ",".join(tags) + "]"

    # Match [&&NHX … ] with or without space after NHX
    pattern = re.compile(r"\[\&\&NHX\s*([^\]]+)\]")
    return pattern.sub(repl, newick)

def annotate_tree(tree, df, rogue_df, taxonomy_df, gcf_df):
    """
    Annotate a tree with a dataframe of metrics
    """

    df.set_index('node', inplace=True)
    rogue_df = rogue_df.set_index('taxon') if rogue_df is not None else None
    taxonomy_df = taxonomy_df.set_index('ID')

    for node in tree.traverse("postorder"):
        if node.is_leaf():
            row = taxonomy_df.loc[node.name] if node.name in taxonomy_df.index else None
            if row is not None:
                node.add_feature('Domain_or_Realm', row['Realm_or_Domain'])
                node.add_feature('Kingdom', row['Kingdom'])
                node.add_feature('Phylum', row['Phylum'])
                node.add_feature('Class', row['Class'])
                node.add_feature('Order', row['Order'])
                node.add_feature('Family', row['Family'])
                node.add_feature('Genus', row['Genus'])
                node.add_feature('Species', row['Species'])
            if rogue_df is not None:
                row = rogue_df.loc[node.name]
                node.add_feature('rogue_metric', float(row['rogue_metric']))
            continue
        if node.name in df.index:
            row = df.loc[node.name]
            node.add_feature('species_connecting', int(row['n_species']))
            node.add_feature('genes_connecting',   int(row['n_genes']))
            row = gcf_df.loc[node.name]
            node.add_feature('gcf_support', float(row['gcf_support']))
        else:
            # If you want defaults on unnamed or unmatched nodes:
            node.add_feature('n_species', 0)
            node.add_feature('n_genes',   0)
        node.add_feature('quartet_support', float(node.support))
    
    newick_str = tree.write(format=1,features=["name", "species_connecting", "genes_connecting", "gcf_support", 'quartet_support', 'rogue_metric', 'Domain_or_Realm', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'], format_root_node=True).strip()
    
    nice_newick_str = nhx_to_nexus(newick_str)

    nexus_lines = ["#NEXUS", "Begin trees;", f"   tree annotated = {nice_newick_str};", "End;"]
    nice_newick_str = "\n".join(nexus_lines) + "\n"

    return nice_newick_str

parser = argparse.ArgumentParser(description='Annotate a species tree with taxonomic + support data.')
parser.add_argument('--input-folder', type=str, help='Path to the input taxa_sampling folder')
parser.add_argument('--output-summaries', type=str, help='Path to the output summaries folder')
parser.add_argument('--output-trees', type=str, help='Path to the output trees folder')
parser.add_argument('--species', type=str, help='Path to the species list file')
parser.add_argument('--genes', type=str, help='Path to the gene trees file')
parser.add_argument('--gene-names', type=str, help='Path to the gene names file')
parser.add_argument('--taxa-sampling', type=bool, help='Whether there is one-by-one taxon sampling')
parser.add_argument('--taxonomy', type=str, help='Taxonomy file')
parser.add_argument('--disjoint', type=str, help='The disjoint set ID')
args = parser.parse_args()

# Logging setup
loglevel = logging.INFO
logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

# Determine tree type 
tree_type = "large"
os.makedirs(os.path.join(args.output_summaries, args.disjoint), exist_ok=True)

# One-by-one taxon sampling
if args.taxa_sampling:
    logging.info("Performing one-by-one taxon sampling...")
    output_csv = os.path.join(args.output_summaries, args.disjoint, 'taxa_sampling_support.csv')
    rogue_df = one_by_one_support(args.input_folder, tree_type, output_csv)
else:
    rogue_df = None

# Make gene presence/absence matrix
matrix, nucleotides = make_matrix(args.genes, args.gene_names, args.species)

# Perform connections sampling
tree = open_species_tree(os.path.join(args.input_folder, 'taxa_sampling', 'full'), tree_type, full_tree=True)

numeric = re.compile(r"^-?\d+(\.\d+)?$")

# Rescue any numeric node.name into support
for n in tree.traverse("postorder"):
    if not n.is_leaf() and n.name and numeric.match(n.name):
        n.support = float(n.name)
        n.name = None

tree = set_internal_node_names(tree)

connections_df = clade_connectivity(matrix, tree)
connections_df.to_csv(os.path.join(args.output_summaries, args.disjoint, 'clade_connectivity.csv'), index=False)

gcf_df = rf_based_gcf(tree, args.genes)
gcf_df.to_csv(os.path.join(args.output_summaries, args.disjoint, 'gcf_support.csv'), index=True)
    
#2 Save the annotated tree as a nexus file
output_tree_file = os.path.join(args.output_trees, args.disjoint, 'annotated_species_tree.nex')
taxonomy_df = pd.read_csv(args.taxonomy, dtype=str)
nexus_str = annotate_tree(tree, connections_df, rogue_df, taxonomy_df, gcf_df)
os.makedirs(os.path.dirname(output_tree_file), exist_ok=True)
with open(output_tree_file, 'w') as f:
    f.write(nexus_str)