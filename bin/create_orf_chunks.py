#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import os
import argparse

parser = argparse.ArgumentParser(description='Create ORF chunks')
parser.add_argument('--input', type=str, required=True, help='txt file containing paths to all nucleotide files')
parser.add_argument('--output', type=str, required=True, help='Output directory')
args = parser.parse_args()

# Create output directory
os.makedirs(args.output, exist_ok=True)
os.makedirs(os.path.join(args.output, 'nucleotides'), exist_ok=True)
os.makedirs(os.path.join(args.output, 'proteins'), exist_ok=True)
actual_output_folder = os.path.join(args.output, 'chunks')
os.makedirs(actual_output_folder, exist_ok=True)

# Add all nucleotides to a list
all_nucleotides = []
with open(args.input, 'r') as f:
    for line in f:
        current_path = line.strip()
        if os.path.isfile(current_path):
            all_nucleotides.append(current_path)
all_nucleotides.sort()

chunk_size = 5

# Create chunks
for i in range(0, len(all_nucleotides), chunk_size):
    chunk = all_nucleotides[i:i+chunk_size]
    with open(os.path.join(actual_output_folder, f'chunk_{i//chunk_size}'), 'w') as f:
        f.write('\n'.join(chunk))