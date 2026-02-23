import os
from ete3 import Tree
from tqdm import tqdm
import argparse

# Loop throughe very tree in the newline-separated treefile and extract the species names from the leaf nodes.
# The species names are in the format: "speciesname_geneID", so we split the leaf name by "_" and take the first part as the species name.
def extract_species_list(treefile, output_file):
    species_set = set()
    with open(treefile, "r") as f:
        for line in tqdm(f, desc="Processing trees"):
            line = line.strip()
            if not line:
                continue
            try:
                tree = Tree(line, format=1)
                for leaf in tree.iter_leaves():
                    species_name = leaf.name.split("_")[0]
                    species_set.add(species_name)
            except Exception as e:
                print(f"Error parsing tree: {e}")
                continue

    with open(output_file, "w") as f:
        for species in sorted(species_set):
            f.write(species + "\n")
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract species names from a newline-separated treefile.")
    parser.add_argument("--input", help="Path to the input treefile (newline-separated Newick format).")
    parser.add_argument("--output", help="Path to the output file where the species list will be saved.")
    args = parser.parse_args()

    extract_species_list(args.input, args.output)