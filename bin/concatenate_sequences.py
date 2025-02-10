#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os

def concatenate_sequence(input_file, output_file):
    # open the input file
    with open(input_file, 'r') as f:
        fna_lines = f.readlines()

    # Delete the headers 
    fna_sequence = "".join(line.strip() for line in fna_lines if not line.startswith(">"))

    # Write the sequence to the output file with a new header: >"input_file_basename"
    fna_basename = os.path.splitext(os.path.basename(input_file))[0]

    with open(output_file, 'w') as f:
        f.write(f">{fna_basename}\n")
        f.write(fna_sequence)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Concatenate all the sequences within a .fna file into a single sequence with one header')
    parser.add_argument('--input', type=str, help='the input file', required=True)
    parser.add_argument('--output', type=str, help='the output file', required=True)
    args = parser.parse_args()

    concatenate_sequence(args.input, args.output)