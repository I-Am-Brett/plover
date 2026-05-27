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
from collections import defaultdict
import ete3
from tqdm import tqdm
import logging
from make_gene_matrix import make_matrix
import re

# -------------------------------
# Parse arguments
# -------------------------------
parser = argparse.ArgumentParser(description='Annotate a species tree with gene presence/absence and gene support metrics.')
parser.add_argument('--species-tree', type=str, required=True, help='Path to the species tree file in Newick format.')
parser.add_argument('--gene-trees', type=str, required=True, help='Path to the gene trees file.')
parser.add_argument('--gene-names', type=str, required=True, help='Path to the gene names file.')
parser.add_argument('--genome-list', type=str, required=True, help='Path to the genome/nucleotide list file.')
parser.add_argument('--output', type=str, required=True, help='Path to the output directory.')
parser.add_argument('--bad-length', type=float, required=True, help='Branch length value considered bad, to be replaced by median of good lengths.')
args = parser.parse_args()

# -------------------------------
# Logging setup
# -------------------------------
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s %(levelname)s: %(message)s',
    datefmt='%Y/%m/%d %I:%M:%S %p'
)
logger = logging.getLogger()

# -------------------------------
# Step 1. Build presence/absence matrix
# -------------------------------
logger.info("Building gene presence/absence matrix...")
binary_matrix, all_species = make_matrix(args.gene_trees, args.gene_names, args.genome_list)

# -------------------------------
# Step 2. Load species tree
# -------------------------------
logger.info("Loading species tree...")
with open(args.species_tree) as f:
    tree_str = f.read()

# 1. Replace any branch lengths that are NaN
tree_str = re.sub(r':-?nan', ':0.0', tree_str, flags=re.IGNORECASE)

# 2. Replace node support values that are just -nan between ) and :
tree_str = re.sub(r'\)\s*-?nan\s*:', '):', tree_str, flags=re.IGNORECASE)

# 3. Replace standalone -nan node labels (not touching branch lengths)
tree_str = re.sub(r'-?nan(?=[,\)])', '', tree_str, flags=re.IGNORECASE)

# Optional: Trim multiple colons or spaces that might have been left behind
tree_str = re.sub(r':+', ':', tree_str)
tree_str = re.sub(r'\s+', '', tree_str)

# 4. Parse safely
species_tree = ete3.Tree(tree_str)
#species_tree = ete3.Tree(args.species_tree, format=2)

# Rename internal nodes
for i, node in enumerate(species_tree.traverse("postorder")):
    if not node.is_leaf():
        node.name = f"node_{i}"

# -------------------------------
# Step 3. Handle bad branch lengths
# -------------------------------
logger.info("Replacing bad branch lengths...")
# Collect all non-bad branch lengths to get median
all_branch_lengths = [n.dist for n in species_tree.traverse() if n.dist != args.bad_length]
if len(all_branch_lengths) == 0:
    logger.warning("No valid branch lengths found! Skipping replacement.")
    median_length = 0.0
else:
    median_length = np.median(all_branch_lengths)

changed_nodes = []  # record node names whose branch length changed

for n in species_tree.traverse():
    if n.dist == args.bad_length:
        n.dist = median_length
        n.was_changed = True
        changed_nodes.append(n.name if n.name else "unnamed_node")
    elif n.dist == 2 * args.bad_length:
        n.dist = median_length / 2
        n.was_changed = True
        changed_nodes.append(n.name if n.name else "unnamed_node")
    else:
        n.was_changed = False

total_branches = sum(1 for n in species_tree.traverse() if n.up is not None)
num_changed = len(changed_nodes)
pct_changed = (num_changed / total_branches * 100) if total_branches > 0 else 0.0

logger.info(f"Replaced {num_changed} / {total_branches} bad branch lengths "
            f"({pct_changed:.2f}% of total) with median: {median_length}")

# -------------------------------
# Step 4. Load gene trees + names
# -------------------------------
logger.info("Loading gene trees and mapping names...")
gene_trees = []
with open(args.gene_trees) as gt, open(args.gene_names) as gn:
    for line_tree, line_name in zip(gt, gn):
        line_tree = line_tree.strip()
        line_name = line_name.strip()
        if not line_tree:
            continue
        try:
            tree = ete3.Tree(line_tree, format=1)
            tree.name = line_name
            gene_trees.append(tree)
        except:
            logger.warning(f"Skipping malformed gene tree: {line_name}")

logger.info(f"Loaded {len(gene_trees)} gene trees.")

# -------------------------------
# Step 5. Calculate metrics for each node
# -------------------------------
logger.info("Calculating node metrics...")

node_stats = []

for node in tqdm(species_tree.traverse("postorder")):
    if node.is_leaf():
        continue

    # Get immediate children and descendant species
    children = node.get_children()
    if len(children) != 2:
        continue

    left_species = set(leaf.name for leaf in children[0])
    right_species = set(leaf.name for leaf in children[1])
    all_descendants = left_species | right_species

    total_gene_trees = 0
    connecting_gene_trees = set()

    for gtree in gene_trees:
        species_in_tree = {leaf.name.split("_")[0] for leaf in gtree.get_leaves()}

        left_has = len(left_species & species_in_tree) > 0
        right_has = len(right_species & species_in_tree) > 0

        if left_has or right_has:
            total_gene_trees += 1

        if left_has and right_has:
            connecting_gene_trees.add(gtree)

    if total_gene_trees > 0:
        gcf = len(connecting_gene_trees) / total_gene_trees
    else:
        gcf = 0

    connectivity = len(connecting_gene_trees)

    # Calculate coverage (species in descendant clade that have any gene from those trees)
    covered_species = set()
    for gtree in connecting_gene_trees:
        for leaf in gtree.get_leaves():
            sp = leaf.name.split("_")[0]
            if sp in all_descendants:
                covered_species.add(sp)

    coverage_count = len(covered_species)
    coverage_pct = coverage_count / len(all_descendants) if len(all_descendants) > 0 else 0

    # Default support + branch length
    support = node.support if node.support is not None else np.nan
    branch_length = node.dist if node.dist is not None else np.nan

    node_stats.append({
        "node": node.name,
        "GCF": gcf,
        "connectivity": connectivity,
        "coverage_count": coverage_count,
        "coverage_pct": coverage_pct,
        "support": support,
        "branch_length": branch_length
    })

# -------------------------------
# Step 6. Output files
# -------------------------------
logger.info("Writing outputs...")

# 1. Branch length change report
report_out = os.path.join(args.output + "_branch_length_report.txt")
with open(report_out, "w") as rep:
    rep.write(f"Changed,{num_changed}\n")
    rep.write(f"Total,{total_branches}\n")
    rep.write(f"Percentage_Changed,{pct_changed:.2f}\n")
    for node_name in changed_nodes:
        rep.write(f"{node_name}\n")
logger.info(f"Wrote branch length change report: {report_out}")

# 2. Save the updated Newick (branch lengths + support)
newick_out = os.path.join(args.output + "_species_tree.nwk")
species_tree.write(outfile=newick_out, format=1)
logger.info(f"Saved updated Newick tree to: {newick_out}")

# 3. Build NHX-annotated tree
logger.info("Building NHX-annotated tree with node stats...")

node_info = {row["node"]: row for row in node_stats}

# Copy tree before labeling
nhx_tree = species_tree.copy(method="deepcopy")

for n in nhx_tree.traverse():
    if n.name in node_info:
        info = node_info[n.name]
        # Attach NHX attributes directly on node
        nhx_data = {}
        for k, v in info.items():
            if k == "node":
                continue
            # keep numeric precision short
            if isinstance(v, float):
                nhx_data[k] = f"{v:.4f}"
            else:
                nhx_data[k] = str(v)
        # Add attributes so ETE3 writes them as NHX
        for k, v in nhx_data.items():
            n.add_feature(k, v)
        n.features.update(nhx_data)

# Save NHX tree (ETE3 writes it when format=1 with [&&NHX:...] blocks)
nhx_out = os.path.join(args.output + "_annotated_species_tree.nhx")
nhx_tree.write(outfile=nhx_out, format=1, features=node_info[next(iter(node_info))].keys())
logger.info(f"Saved annotated NHX tree to: {nhx_out}")

# 4. Node stats CSV (unchanged)
stats_out = os.path.join(args.output + "_node_supports.csv")
pd.DataFrame(node_stats).to_csv(stats_out, index=False)
logger.info(f"Saved node stats to: {stats_out}")

logger.info("Tree output complete.")

# -------------------------------
# Step 7. Compute RED distances and write RED-scaled tree
# -------------------------------
logger.info("Calculating RED (Parks et al.) and exporting RED-scaled tree...")

# Postorder: compute tip_count and sum_to_tips for each node
tip_count = {}
sum_to_tips = {}

for n in species_tree.traverse("postorder"):
    nid = id(n)
    if n.is_leaf():
        tip_count[nid] = 1
        sum_to_tips[nid] = 0.0
    else:
        total_tips = 0
        total_sum = 0.0
        for ch in n.children:
            cid = id(ch)
            bl = ch.dist if ch.dist is not None else 0.0
            total_tips += tip_count[cid]
            total_sum += sum_to_tips[cid] + tip_count[cid] * bl
        tip_count[nid] = total_tips
        sum_to_tips[nid] = total_sum

# Precompute b = average distance from node to its descendant tips
avg_to_tips = {}
for n in species_tree.traverse("preorder"):
    nid = id(n)
    c = tip_count[nid]
    s = sum_to_tips[nid]
    avg_to_tips[nid] = (s / c) if c > 0 else 0.0

# Assign REDs (root RED = 0); RED(child) = P + (a/(a+b))*(1-P)
reds = {}
reds[id(species_tree)] = 0.0
for p in species_tree.traverse("preorder"):
    P = reds[id(p)]
    for ch in p.children:
        a = ch.dist if ch.dist is not None else 0.0
        b = avg_to_tips[id(ch)]
        denom = a + b
        child_red = P + (a / denom) * (1.0 - P) if denom > 0.0 else P
        reds[id(ch)] = child_red

# Store RED on nodes (handy for stats table), then build ΔRED-length tree
for n in species_tree.traverse():
    n.add_features(RED=reds[id(n)])

# make deep copy for RED-scaled branch lengths
red_tree = species_tree.copy(method="deepcopy")

# transfer RED attributes by matching node names
name_to_red = {n.name: n.RED for n in species_tree.traverse() if n.name}

for n in red_tree.traverse("preorder"):
    if n.up is None:
        n.dist = 0.0
    else:
        parent_RED = name_to_red.get(n.up.name, 0.0)
        node_RED = name_to_red.get(n.name, parent_RED)
        delta = node_RED - parent_RED
        if delta < 0 and abs(delta) < 1e-12:
            delta = 0.0
        n.dist = float(delta)

# Save RED-scaled tree (plain Newick). This will be ultrametric (tips align).
red_tree_out = os.path.join(args.output + "_RED_distance_tree.nwk")
red_tree.write(outfile=red_tree_out, format=1)
logger.info(f"Saved RED-scaled tree to: {red_tree_out}")

# (Optional) also add RED to node_stats rows if you want it in the TSV
for n in species_tree.traverse():
    for row in node_stats:
        if row["node"] == n.name:
            row["RED"] = n.RED
            break