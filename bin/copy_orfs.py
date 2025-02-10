#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os

def copy_orfs_func(input, output):
    # Get the fna file
    with open(input, 'r') as f:
        fna_lines = fna.readlines()
        
    # Get the full sequence from the fna file (assuming one long line of sequence)
    fna_sequence = "".join(line.strip() for line in fna_lines if not line.startswith(">"))

    fna_basename = os.splitext(os.path.basename(input))[0]
    faa_path = os.path.join(output, "proteins", f"{fna_basename}.faa")
    ffn_path = os.path.join(output, "nucleotides", f"{fna_basename}.ffn")

    with open(faa_path, 'r') as faa, open(ffn_path, 'w') as ffn:
        for line in faa:
            if line.startswith(">"):
                # Extract the starting and ending codons
                parts = line.split()
                identifier = parts[0]
                coords = identifier.split(":")
                start = int(coords[1])
                end = int(coords[2])

                # Write the header to the output .ffn file
                ffn.write(line)

                # Extract the sequence from the fna based on the provided range
                sequence = fna_sequence[start-1:end]  # Adjust for 0-based index

                # Write the sequence to the .ffn file
                ffn.write(sequence + "\n")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Create the .ffn files from the matching .faa files')
    parser.add_argument('--input', type=str, help='the input directory', required=True)
    parser.add_argument('--output', type=str, help='the output directory', required=True)
    args = parser.parse_args()

    copy_orfs_func(args.input, args.output)