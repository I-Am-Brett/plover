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
from collections import defaultdict
import heapq

# Stolen from https://github.com/lh3/readfq/blob/master/readfq.py
def readfq(fp): # this is a generator function
    last = None # this is a buffer keeping the last unprocessed line
    while True: # mimic closure; is it a bad idea?
        if not last: # the first record or a record following a fastq
            for l in fp: # search for the start of the next record
                if l[0] in '>@': # fasta/q header line
                    last = l[:-1] # save this line
                    break
        if not last: break
        name, seqs, last = last[1:].partition(" ")[0], [], None
        for l in fp: # read the sequence
            if l[0] in '@+>':
                last = l[:-1]
                break
            seqs.append(l[:-1])
        if not last or last[0] != '+': # this is a fasta record
            yield name, ''.join(seqs), None # yield a fasta record
            if not last: break
        else: # this is a fastq record
            seq, leng, seqs = ''.join(seqs), 0, []
            for l in fp: # read the quality
                seqs.append(l[:-1])
                leng += len(l) - 1
                if leng >= len(seq): # have read enough quality
                    last = None
                    yield name, seq, ''.join(seqs); # yield a fastq record
                    break
            if last: # reach EOF before reading enough quality
                yield name, seq, None # yield a fasta record instead
                break

def get_hmms1_inputs(input):
    if not os.path.exists(args.proteomes) or not os.path.exists(args.mmseqs2) or not os.path.exists(input):
        logging.error("Proteomes or mmseqs2 file does not exist")
        exit(1)
    name_to_seq = {}
    with open(args.proteomes) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq
    mmseqs2_to_seqs = defaultdict(list)
    with open(args.mmseqs2) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                mmseqs2_id = parts[0]
                gene = parts[1]
                seq = name_to_seq.get(gene, None)
                mmseqs2_to_seqs[mmseqs2_id].append(seq)

    # get the 'size' of all the mmseqs2's gene sequences
    input_file_sizes = {}
    for mmseqs2_id, seqs in mmseqs2_to_seqs.items():
        total_size = sum(len(seq) for seq in seqs if seq is not None)
        input_file_sizes[mmseqs2_id] = total_size
    
    # Read the input file which contains the following format: plm_cluster_id,mmseqs2_id
    input_files = {}
    with open(input, 'r') as f:
        for line in f:
            parts = line.strip().split(',')
            if len(parts) == 2:
                plm_cluster_id, mmseqs2_id = parts
                if mmseqs2_id in mmseqs2_to_seqs:
                    input_files[f"{plm_cluster_id},{mmseqs2_id}"] = input_file_sizes.get(mmseqs2_id, 0)
    return input_files
    
def get_hmms2_inputs(input):
    input_file_sizes = {}
    
    # input is a folder. Inside every folder is many files called "xyz.hmm"
    # We want to treat each folder as a separate input, and get the cumulative size of all the files inside that folder as the size of the input
    input_dirs = [os.path.join(input, d) for d in os.listdir(input) if os.path.isdir(os.path.join(input, d))]
    for input_dir in input_dirs:
        total_size = 0
        for root, dirs, files in os.walk(input_dir):
            for file in files:
                if file.endswith('.hmm'):
                    file_path = os.path.join(root, file)
                    total_size += os.path.getsize(file_path)
        input_file_sizes[input_dir] = total_size
    return input_file_sizes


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
    for input_file in input_files:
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

    for file_path, size in sorted_files:
        # Assign the file to the chunk with the current lowest total size
        total_size, chunk_id = heapq.heappop(heap)
        chunks[chunk_id].append(file_path)
        # Push the updated total size back into the heap
        heapq.heappush(heap, (total_size + size, chunk_id))
    
    return chunks

def write_chunks_to_files(chunks, output, max_chunks):
    # Write the chunks to the output directory (one file = one chunk. Newline-separated file paths).
    # Always emit exactly max_chunks files (chunk_0.txt .. chunk_{max_chunks-1}.txt), touching the
    # empty ones, so downstream Snakemake rules can rely on a fixed, statically-known chunk set
    # (no checkpoint/glob_wildcards needed).
    os.makedirs(output, exist_ok=True)
    for chunk_id in range(max_chunks):
        files = chunks.get(chunk_id, [])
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
    parser.add_argument('--type', type=str, required=True, choices=['gene_prediction', 'hmms1', 'hmms2', 'gene_cluster_reduction', 'deepclust'], help='Type of chunking to perform')
    parser.add_argument('--proteomes', type=str, default=None, help='Path to the proteomes file (only required for hmms1 type)')
    parser.add_argument('--mmseqs2', type=str, default=None, help='Path to the mmseqs2 file (only required for hmms1 type)')
    args = parser.parse_args()

    logging.info(f"Creatomg chunks for {args.type} with max chunks {args.max_chunks}")

    logging.info(f"Reading input files from {args.input}")
    if args.type == 'hmms1':
        input_file_sizes = get_hmms1_inputs(args.input)
    elif args.type == 'hmms2':
        if os.path.exists(args.input):
            input_file_sizes = get_hmms2_inputs(args.input)
        else:
            # No new HMMs to search: still emit a full set of (empty) padded chunks so the
            # downstream rule set stays fixed.
            input_file_sizes = {}
    else:
        input_files = get_input_files(args.input, args.type)
        if len(input_files) == 0:
            if args.type == 'deepclust':
                logging.info(f"No input FASTA files found in {args.input}; writing empty chunk directory and exiting.")
                os.makedirs(args.output, exist_ok=True)
                exit(0)
            logging.error(f"No input files found in {args.input}")
            exit(1)
    if args.type != 'hmms1' and args.type != 'hmms2':
        if len(input_files) <= args.max_chunks:
            logging.info(f"Found {len(input_files)} input files (fewer than {args.max_chunks} max chunks), no need to perform chunking")
            chunks = defaultdict(list)
            for i, file in enumerate(input_files):
                chunks[i].append(file)
            fake_test = False
        else:
            fake_test = True 
    else: 
        fake_test = True

    if fake_test:
        logging.info(f"Getting input file sizes")
        if args.type != 'hmms1' and args.type != 'hmms2':
            input_file_sizes = get_input_file_sizes(input_files)
        logging.info(f"Creating 'roughly' equal-sized chunks")
        chunks = chunk_files(input_file_sizes, args.max_chunks)

    logging.info(f"Writing chunks to {args.output}")
    write_chunks_to_files(chunks, args.output, args.max_chunks)

    logging.info(f"Done :P")
