#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import logging
import sys
import os
import polars as pl
from collections import defaultdict, Counter
import pandas as pd
from tqdm import tqdm

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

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

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--input', help='mmseqs cluster fastaish file', required=True)
    parent_parser.add_argument('--clusters', help='output directory', required=True)
    parent_parser.add_argument('--proteome', help='proteome fasta file', required=True)
    parent_parser.add_argument('--output', help='output directory', required=True)
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read the input file (newline list of chosen gene clusters)
    chosen_genes = []
    with open(args.input, 'r') as f:
        for line in f:
            chosen_genes.append(line.strip())
    logging.info(f"Read {len(chosen_genes)} chosen gene clusters from {args.input}")

    # Read the clusters file
    clusters_df = pl.read_csv(args.clusters, separator='\t', has_header=False)
    clusters_df.columns = ['cluster', 'gene']
    print(clusters_df.head())
    # Create a dictionary to hold the chosen gene clusters
    cluster_gene_dict = defaultdict(list)
    for row in clusters_df.iter_rows(named=True):
        if str(row['cluster']) in chosen_genes:
            cluster_gene_dict[str(row['cluster'])].append(row['gene'])
    print(cluster_gene_dict)

    # Read the proteome file
    name_to_seq = {}
    with open(args.proteome) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq

    # Write out the chosen gene clusters
    logging.info("Writing out clusters")
    for cluster_key in tqdm(chosen_genes, desc="Writing out clusters"):
        if len(cluster_key) >= 2:
            # Do cool subfolder thing so BK01AB.faa goes into {clusters_dir}/BK/01/BK01AB.faa
            first_two_characters = cluster_key[:2]
            os.makedirs(os.path.join(args.output, first_two_characters), exist_ok=True)
            if len(cluster_key) >=4:
                next_characters = cluster_key[2:4]
                os.makedirs(os.path.join(args.output, first_two_characters, next_characters), exist_ok=True)
                cluster_output_file = os.path.join(args.output, first_two_characters, next_characters, f"{cluster_key}.faa")
            else:
                cluster_output_file = os.path.join(args.output, first_two_characters, f"{cluster_key}.faa")
        else:
                cluster_output_file = os.path.join(args.output, f"{cluster_key}.faa")
        
        with open(cluster_output_file, 'w') as out:
            for gene in cluster_gene_dict[cluster_key]:
                out.write(f'>{gene}\n{name_to_seq[gene]}\n')