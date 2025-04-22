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
import networkx as nx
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
    parent_parser.add_argument('--input-clusters', help='mmseqs cluster fastaish file', required=True)
    parent_parser.add_argument('--proteome', help='proteome fasta file', required=True)
    parent_parser.add_argument('--output-clusters', help='output directory', required=True)
    parent_parser.add_argument('--multi-copy', help='whether to include multiple-copy genes or discard them (True / False)', required=True)
    parent_parser.add_argument('--output-consensus', help='Which step in the homology detection process are we', required=True)
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Make the chunks, and clusters folders
    logging.info("Making output folders")
    os.makedirs(args.output_clusters, exist_ok=True)

    # Read the clusters file
    logging.info("Reading in the clusters")
    clusters_file = pl.read_csv(args.input_clusters, separator='\t', has_header=False).rename({"column_1": "cluster_id", "column_2": "gene"})
    clusters_dict = defaultdict(list)
    for cluster_id, gene in zip(clusters_file["cluster_id"], clusters_file["gene"]):
        clusters_dict[cluster_id].append(gene)

    cluster_counter = Counter({k: len(v) for k, v in clusters_dict.items()})

    # Remove clusters with > (number of species * 6) members
    species = set()
    for cluster in clusters_dict.keys():
        for gene in clusters_dict[cluster]:
            species.add(gene.split('_')[0])
    species_count = len(species)
    max_size = species_count * 6
    logging.info(f"Removing clusters with > {max_size} members")
    ok_clusters = [k for k, v in cluster_counter.items() if v <= max_size]

    # Create a list of clusters with only one member. Remove them from the ok_clusters list, but still keep track of them in a separate list
    single_clusters = [k for k, v in cluster_counter.items() if v == 1]
    ok_clusters = [k for k in ok_clusters if k not in single_clusters]
    logging.info(f"Found {len(single_clusters)} single clusters")

    if args.multi_copy == False:
        # Remove clusters with multiple genes from the same species
        logging.info("Removing clusters with multiple genes from the same species")
        ok_clusters = [k for k in ok_clusters if len(set([gene.split('_')[0] for gene in clusters_dict[k]])) == len(clusters_dict[k])]


    # Iterate through the proteome, writing out each protein to its cluster
    logging.info("Reading proteome")
    name_to_seq = {}
    with open(args.proteome) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq

    # Write out the OK Clusters
    logging.info("Writing out clusters")
    # New tactic, instead of symlinking the .hmm files, we will open the consensus sequence file, identify the matching consensus sequence, and copy it into the new consensus sequence file
    sequences_to_write = []
    for cluster_key in tqdm(ok_clusters, desc="Writing out clusters"):
        # Do cool subfolder thing so BK01AB.faa goes into {clusters_dir}/BK/01/BK01AB.faa
        if len(cluster_key) > 2:
            first_two_characters = cluster_key[:2]
            os.makedirs(os.path.join(args.output_clusters, first_two_characters), exist_ok=True)
            if len(cluster_key) > 4:
                next_two_characters = cluster_key[2:4]
                os.makedirs(os.path.join(args.output_clusters, first_two_characters, next_two_characters), exist_ok=True)
                cluster_output_file = os.path.join(args.output_clusters, first_two_characters, next_two_characters, f"{cluster_key}.faa")
            else:
                cluster_output_file = os.path.join(args.output_clusters, first_two_characters, f"{cluster_key}.faa")
        else:
            cluster_output_file = os.path.join(args.output_clusters, f"{cluster_key}.faa")
        
        with open(cluster_output_file, 'w') as out:
            for gene in clusters_dict[cluster_key]:
                out.write(f'>{gene}\n{name_to_seq[gene]}\n')
    
    # Write out the singleton clusters to the consensus output
    with open(os.path.join(args.output_consensus), 'w') as out:
        for cluster_key in tqdm(single_clusters, desc="Writing out single clusters"):
            for gene in clusters_dict[cluster_key]:
                out.write(f'>{gene}-consensus\n{name_to_seq[gene]}\n')

    logging.info("Finished!")
