#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import datetime
import os
import re
import logging
from tqdm import tqdm, utils
from collections import defaultdict
import heapq

# Get all the input files to chunk together.
def get_input_files(input, type):
    input_files = []
    if os.path.exists(input):
        if type == 'gene_prediction':
            with open(input, 'r') as f:
                input_files = f.read().splitlines()
        else:
            for root, dirs, files in os.walk(input):
                for file in files:
                    if file.endswith('.faa') or file.endswith('.fasta'):
                        input_files.append(os.path.join(root, file))
    else:
        logging.error(f"Input file/folder {input} does not exist")
        exit(1)
    return input_files

def get_input_file_sizes(input_files):
    input_file_sizes = {}
    for input_file in tqdm(input_files, desc="Getting input file sizes"):
        if os.path.exists(input_file):
            input_file_sizes[input_file] = os.path.getsize(input_file)
        else:
            logging.error(f"Input file {input_file} does not exist")
            exit(1)
    return input_file_sizes

def chunk_files(input_file_sizes, max_chunks):
    # Sort files by size in descending order
    sorted_files = sorted(input_file_sizes.items(), key=lambda x: x[1], reverse=True)

    # Create a min-heap to keep track of the current total size of each chunk
    heap = [(0, i) for i in range(max_chunks)] # (total_size, chunk_id)
    heapq.heapify(heap)

    chunks = defaultdict(list)

    for file_path, size in tqdm(sorted_files, desc="Creating chunks"):
        # Assign the file to the chunk with the current lowest total size
        total_size, chunk_id = heapq.heappop(heap)
        chunks[chunk_id].append(file_path)
        # Push the updated total size back into the heap
        heapq.heappush(heap, (total_size + size, chunk_id))
    
    return chunks

def write_chunks_to_files(chunks, output):
    # Write the chunks to the output directory (one file = one chunk. Newline-separated file paths)
    os.makedirs(output, exist_ok=True)
    for chunk_id, files in tqdm(chunks.items(), desc="Writing chunks to files"):
        with open(os.path.join(output, f"chunk_{chunk_id}.txt"), 'w') as f:
            for file_path in files:
                f.write(file_path + '\n')

if __name__ == '__main__':
    # Set up the logger
    loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Set up the argument parser
    parser = argparse.ArgumentParser(description='Create chunks of files')
    parser.add_argument('--input', type=str, required=True, help='Path to the input file/folder')
    parser.add_argument('--output', type=str, required=True, help='Path to the output folder')
    parser.add_argument('--max-chunks', type=int, default=100, help='Maximum number of chunks to create')
    parser.add_argument('--type', type=str, required=True, choices=['gene_prediction', 'homology_detection', 'gene_cluster_reduction'], help='Type of chunking to perform')
    args = parser.parse_args()

    logging.info(f"Creatomg chunks for {args.type} with max chunks {args.max_chunks}")

    logging.info(f"Reading input files from {args.input}")
    input_files = get_input_files(args.input, args.type)
    if len(input_files) == 0:
        logging.error(f"No input files found in {args.input}")
        exit(1)
    elif len(input_files) <= args.max_chunks:
        logging.info(f"Found {len(input_files)} input files (fewer than {args.max_chunks} max chunks), no need to perform chunking")
        chunks = defaultdict(list)
        for i, file in enumerate(input_files):
            chunks[i].append(file)

    elif len(input_files) > args.max_chunks:
        logging.info(f"Found {len(input_files)} input files, creating chunks for them")
        logging.info(f"Getting input file sizes")
        input_file_sizes = get_input_file_sizes(input_files)
        logging.info(f"Creating 'roughly' equal-sized chunks")
        chunks = chunk_files(input_file_sizes, args.max_chunks)

    logging.info(f"Writing chunks to {args.output}")
    write_chunks_to_files(chunks, args.output)

    logging.info(f"Done :P")