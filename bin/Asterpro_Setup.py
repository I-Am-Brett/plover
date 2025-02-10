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

def extract_and_format_headers(input_folder1, output_file1):
    # Define a regular expression pattern to match the headers
    pattern = re.compile(r'^>([^_]+)_(.+)$')

    with open(output_file1, 'w') as outfile:
        # Iterate over all files in the input folder
        files_list = os.listdir(input_folder1)
        for filename in tqdm(files_list, desc="Processing .aln files"):
            if filename.endswith(".aln"):
                filepath = os.path.join(input_folder1, filename)
                
                with open(filepath, 'r') as infile:
                    for line in infile:
                        if line.startswith(">"):
                            match = pattern.match(line.strip())
                            if match:
                                species_name, gene_id = match.groups()
                                formatted_header = f"{species_name}_{gene_id} {species_name}"
                                outfile.write(formatted_header + '\n')

def merge_files(input_folder2, output_file2):
    with open(output_file2, 'w') as outfile:
        # Use glob to find all .contree files in the input folder
        files = glob.glob(f"{input_folder2}/*.contree")
        
        # Iterate over each file
        for file_path in tqdm(files, desc = "Processing .contree files"):
            # Open each file and read its content
            with open(file_path, 'r') as infile:
                content = infile.read().strip()
                
                # Write the content to the output file
                outfile.write(content + '\n')

def merge_speciesrax_files(input_folder3, output_file3):
    with open(output_file3, 'w') as outfile:
        # Use glob to find all .contree files in the input folder
        files = glob.glob(f"{input_folder3}/*/species_trees/inferred_species_tree.newick")
        
        # Iterate over each file
        for file_path in tqdm(files, desc = "Processing speciesrax files"):
            # Open each file and read its content
            with open(file_path, 'r') as infile:
                content = infile.read().strip()
                
                # Write the content to the output file
                outfile.write(content + '\n')

def merge_pruned_files(input_folder4, output_file4):
    with open(output_file4, 'w') as outfile:
        # Use glob to find all .contree files in the input folder
        files = glob.glob(f"{input_folder4}/*/*.contree.pruned")
        
        # Iterate over each file
        for file_path in tqdm(files, desc = "Processing pruned files"):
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

    input_folder1 = os.path.join(folder, "6_alignments")
    output_file1 = os.path.join(folder, "AsterPro3/Map")
    input_folder2 = os.path.join(folder, "8_gene_trees")
    output_file2 = os.path.join(folder, "AsterPro3/Trees_Full.nwk")
    # input_folder3 = os.path.join(folder, "SpeciesRaxes")
    # output_file3 = os.path.join(folder, "AsterPro3/Trees_SpeciesRax.nwk")
    # input_folder4 = os.path.join(folder, "9_subsets")
    # output_file4 = os.path.join(folder, "AsterPro3/Pruned_Trees.nwk")
    outfolder = os.path.join(folder, "AsterPro3")

    os.makedirs(outfolder, exist_ok=True)




    #f"{folder}/5_orthology_clusters/"  # Replace with your folder path
    #output_file1 = f"{folder}/AsterPro3/Map"  # Output file name
    #input_folder2 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Gammaproteobacteria_100ish/10_species_rax3_17_06_24"
    #input_folder2 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Gammaproteobacteria_100ish/9_subsets"
    ##input_folder2 = "/home/n10461116/work/Brett/4_PositiveControls/Viruses/Duplodnaviria/8_gene_trees_lg_g"
    #output_file2 = "/home/n10461116/work/Brett/4_PositiveControls/Viruses/Duplodnaviria/AsterPro3/Trees_Full.nwk"
    #input_folder3 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_2/Speciesraxes"
    #output_file3 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_2/AsterPro3/Trees_SpeciesRax.nwk"
    #input_folder4 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_2/9_subsets"
    #output_file4 = "/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_2/AsterPro3/Pruned_Trees.nwk"

    #Make outfolder /home/n10461116/work/Brett/4_PositiveControls/Viruses/ICTV_1/Output/AsterPro3/

    extract_and_format_headers(input_folder1, output_file1)
    merge_files(input_folder2, output_file2)
    #merge_speciesrax_files(input_folder3, output_file3)
    #merge_pruned_files(input_folder4, output_file4)