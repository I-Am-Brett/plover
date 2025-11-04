import argparse
from ete3 import Tree
import os
from tqdm import tqdm
import math
import dendropy

parser = argparse.ArgumentParser(description='Compare two phylogenetic trees and report differences.')
parser.add_argument('--tree1', type=str, required=True, help='Path to the first tree.')
parser.add_argument('--tree2', type=str, required=True, help='Path to the second tree.')
parser.add_argument('--iters', type=str, required=True, help='Count of permutations for RF P-value.')
args = parser.parse_args()

tree1 = Tree(args.tree1)
tree2 = Tree(args.tree2)

# Check if the trees have the same set of leaves
leaves1 = set(tree1.get_leaf_names())
leaves2 = set(tree2.get_leaf_names())
if leaves1 != leaves2:
    print("The trees do not have the same set of leaves.")
    exit(1)

# Compute Robinson-Foulds distance
rfs = tree1.robinson_foulds(tree2, unrooted_trees=True)
rf_distance, max_rf = rfs[0], rfs[1]
normalised_rf = rf_distance / max_rf

# Compute the KF branch length distance
def branch_map(tree):
    m = {}
    for node in tree.traverse("preorder"):
        if node.up is None:
            continue  # skip root
        clade = frozenset(leaf.name for leaf in node.get_leaves())
        m[clade] = node.dist if node.dist is not None else 0.0
    return m
m1 = branch_map(tree1)
m2 = branch_map(tree2)
all_clades = set(m1.keys()) | set(m2.keys())

# Sum of squared branch length differences
ssd = 0.0
for c in all_clades:
    b1 = m1.get(c, 0.0)
    b2 = m2.get(c, 0.0)
    ssd += (b1 - b2) ** 2

kf_distance = math.sqrt(ssd)
ref_norm = math.sqrt(sum(b ** 2 for b in m2.values()))
normalised_kf = kf_distance / ref_norm

leaf_names = dendropy.TaxonNamespace(list(leaves1))
normalised_rfs_below_obs = 0
ref_tree = dendropy.Tree.get(path=args.tree2, schema="newick", rooting="default-unrooted")
tns = ref_tree.taxon_namespace
for i in tqdm(range(int(args.iters)), desc="RF permutations"):
    rand_tree = dendropy.simulate.treesim.uniform_pure_birth_tree(taxon_namespace=tns)
    rf2 = dendropy.calculate.treecompare.symmetric_difference(ref_tree, rand_tree)
    if rf2 <= rf_distance:
        normalised_rfs_below_obs += 1

p_value = (normalised_rfs_below_obs) / (int(args.iters) + 1)

print(f"Robinson-Foulds distance: {rf_distance}")
print(f"Normalised RF distance: {normalised_rf}")
print(f"KF branch length distance: {kf_distance}")
print(f"Normalised KF distance: {normalised_kf}")
print(f"RF permutations test p-value: {p_value}")
print(f"Number of permutations: {args.iters}")
