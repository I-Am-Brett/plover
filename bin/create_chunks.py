#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os
from collections import defaultdict
from tqdm import tqdm

def create_chunks_func(input, output, chunk_size):
    all_files = os.listdir(input)
    # remove the .snakemake_timestamp
    all_files = [file for file in all_files if not file.endswith('.snakemake_timestamp')] 
    all_files_headers = {}
    # Loop through all_files and count how many ">" are in each file
    for all_file in tqdm(all_files):
        with open(os.path.join(input, all_file), 'r') as f:
            all_files_headers[all_file]=(f.read().count(">"))

    # Cluster the files based on the number of headers
    current_chunk = 0
    next_chunk = current_chunk + 1
    current_headers_count = 0
    chunks = defaultdict(list)
    for all_file in tqdm(all_files_headers.keys()):
        all_file_header = all_files_headers[all_file]
        if all_file_header > chunk_size:
            chunks[next_chunk].append(all_file)
            next_chunk += 1
            continue
        chunks[current_chunk].append(all_file)
        current_headers_count += all_files_headers[all_file]
        if current_headers_count > chunk_size:
            current_chunk = next_chunk
            current_headers_count = 0
            next_chunk = current_chunk + 1

    # Write the chunks to the output directory in txt files
    for chunk in tqdm(chunks):
        with open(os.path.join(output, f"chunk_{chunk}.txt"), 'w') as f:
            for chunk_file in chunks[chunk]:
                f.write(chunk_file + '\n')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Create chunks of files')
    parser.add_argument('--input', type=str, required=True, help='Path to the input directory')
    parser.add_argument('--output', type=str, required=True, help='Path to the output directory')
    parser.add_argument('--chunk-size', type=int, required=True, help='Size of the chunks')
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    create_chunks_func(args.input, args.output, args.chunk_size)