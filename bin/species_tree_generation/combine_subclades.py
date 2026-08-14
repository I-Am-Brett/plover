#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import pandas as pd
import numpy as np
import argparse
import os
from collections import defaultdict
from tqdm import tqdm
import ete3

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Graft subclade trees onto the master tree')
    parser.add_argument('--input', type=str, help='The SpeciesRax folder')
    parser.add_argument('--output', type=str, help='The output folder')
    parser.add_argument('--backbone', type=str, help='The master tree file')
    args = parser.parse_args()

    # Create a list of tree names (e.g., args.input/{name}/species_trees/inferred_species_tree.newick)
    # args.input is the SpeciesRax output folder, which also holds the backbone run and,
    # on a re-run, the final support run - neither is a subclade.
    all_species_trees = [
        subclade for subclade in os.listdir(args.input)
        if subclade != "backbone"
        and os.path.isfile(os.path.join(args.input, subclade, "species_trees", "inferred_species_tree.newick"))
    ]

    # Load the master tree
    #master_tree = ete3.Tree(os.path.join(args.input, "master", "species_trees", "inferred_species_tree.newick"), format=1)
    master_tree = ete3.Tree(args.backbone, format=1)


    overwrite_root = False
    for subclade in tqdm(all_species_trees, desc="Pruning master tree"):
        # Get every single clade in the whole tree
        all_clades = master_tree.get_descendants()
        
        # If the subclade is the root, just replace the master tree with the subclade tree
        if subclade == master_tree.name:
            overwrite_root = True
            continue

        # Get the subclade in the master tree
        subclade_name = [clade for clade in all_clades if clade.name == subclade]
        subclade_clade = subclade_name[0]

        # Find all the descendants of the subclade in the master tree
        subclade_descendants = subclade_clade.get_descendants()

        # Remove the subclade descendants from the all_clades list
        all_clades = [clade for clade in all_clades if clade not in subclade_descendants]

        # Prune the master tree to the all_clades list
        master_tree.prune(all_clades)

        # Rename the subclade in the master tree to "frankenstein_{subclade}"
        subclade_clade.name = f"frankenstein_{subclade}"

    if overwrite_root:
        master_tree = ete3.Tree(os.path.join(args.input, all_species_trees[0], "species_trees", "inferred_species_tree.newick"), format=1)
    else:
        i = 0
        for subclade in tqdm(all_species_trees, desc="grafting subclades onto master tree"):
            # Load the subclade tree
            subclade_tree = ete3.Tree(os.path.join(args.input, subclade, "species_trees/inferred_species_tree.newick"), format=1)
            # Loop through every internal clade and rename it to "f{i}"
            for node in subclade_tree.traverse():
                if not node.is_leaf():
                    node.name = f"f{i}"
                    i += 1

            # Replace the master tree subclade with the subclade tree (the root of the subclade tree and the master tree's subclade tip become one)
            subclade_clade = master_tree.search_nodes(name=f"frankenstein_{subclade}")[0]
            subclade_clade.add_child(subclade_tree)

            # Make sure the master tree clade and the subclade root are merged into one (rather than the subclade tree being a child of the master tree clade)
            subclade_clade.delete()
        
        # Loop through every internal clade in the master tree and continue renaming them to "f{i}" (obviously, don't rename the subclade clades)
        for node in master_tree.traverse():
            if not node.is_leaf() and not node.name.startswith("f"):
                node.name = f"f{i}"
                i += 1

    # Write the master tree to the output file
    master_tree.write(outfile=os.path.join(args.output), format=1, format_root_node=True)