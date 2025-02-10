#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import os
import argparse

def create_orf_chunks_func(input, output, chunk_size):
    # Add all nucleotides to a list
    all_nucleotides = []
    with open(input, 'r') as f:
        for line in f:
            current_path = line.strip()
            if os.path.isfile(current_path):
                all_nucleotides.append(current_path)
    all_nucleotides.sort()

    # Create output directory
    os.makedirs(output, exist_ok=True)
    os.makedirs(os.path.join(output, 'nucleotides'), exist_ok=True)
    os.makedirs(os.path.join(output, 'proteins'), exist_ok=True)
    actual_output_folder = os.path.join(output, 'chunks')
    os.makedirs(actual_output_folder, exist_ok=True)

    # Create chunks
    chunk_number = 0
    chunk = []
    for nucleotide in all_nucleotides:
        chunk.append(nucleotide)
        if len(chunk) == chunk_size:
            with open(os.path.join(actual_output_folder, f'chunk_{chunk_number}'), 'w') as f:
                f.write('\n'.join(chunk))
            chunk_number += 1
            chunk = []

    # Write remaining nucleotides to the last chunk
    if chunk:
        with open(os.path.join(actual_output_folder, f'chunk_{chunk_number}'), 'w') as f:
            f.write('\n'.join(chunk))

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Create ORF chunks')
    parser.add_argument('--input', type=str, required=True, help='txt file containing paths to all nucleotide files')
    parser.add_argument('--output', type=str, required=True, help='Output directory')
    args = parser.parse_args()

    create_orf_chunks_func(args.input, args.output, 15)
