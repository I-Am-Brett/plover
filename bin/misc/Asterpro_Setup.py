#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import re
import os
import glob
from tqdm import tqdm
import argparse

def extract_and_format_headers(filepath, output_file1):
    with open(output_file1, 'w') as outfile:
        with open(filepath, 'r') as infile:
            for line in tqdm(infile):
                if line.startswith(">"):
                    species_name, gene_id = line[1:].strip().split("_", 1)
                    formatted_header = f"{species_name}_{gene_id} {species_name}"
                    outfile.write(formatted_header + '\n')

def merge_files(input_folder2, output_file2):
    with open(output_file2, 'w') as outfile:
        # Use glob to find all .treefile files in the input folder (including nested)
        files = glob.glob(f"{input_folder2}/**/*.treefile", recursive=True)
        
        # Iterate over each file
        for file_path in tqdm(files, desc = "Processing .treefile files"):
            # Open each file and read its content
            with open(file_path, 'r') as infile:
                content = infile.read().strip()
                
                # Write the content to the output file
                outfile.write(content + '\n')

if __name__ == "__main__":
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--folder', help='cluster files', required=True)
    args = parent_parser.parse_args()

    folder = args.folder

    input_file1 = os.path.join(folder, "1_proteomes.fasta")
    output_file1 = os.path.join(folder, "AsterPro3/Map")
    input_folder2 = os.path.join(folder, "8_gene_trees")
    output_file2 = os.path.join(folder, "AsterPro3/Trees_Full.nwk")

    outfolder = os.path.join(folder, "AsterPro3")
    os.makedirs(outfolder, exist_ok=True)

    extract_and_format_headers(input_file1, output_file1)
    merge_files(input_folder2, output_file2)
