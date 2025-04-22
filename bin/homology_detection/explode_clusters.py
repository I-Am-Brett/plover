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

# Make the output folders
def make_output_folders(output_directory, step):
    os.makedirs(output_directory, exist_ok=True)
    if step == "initial":
        os.makedirs(os.path.join(output_directory, "3.1_original_clusters"), exist_ok=True)
        os.makedirs(os.path.join(output_directory, "3.1_original_clusters", 'chunks'), exist_ok=True)
        os.makedirs(os.path.join(output_directory, "3.1_original_clusters", 'clusters'), exist_ok=True)
        return os.path.join(output_directory, "3.1_original_clusters", 'chunks'), os.path.join(output_directory, "3.1_original_clusters", 'clusters')
    elif step == "hmm":
        os.makedirs(os.path.join(output_directory, "3.2_refined_clusters"), exist_ok=True)
        os.makedirs(os.path.join(output_directory, "3.2_refined_clusters", 'chunks'), exist_ok=True)
        os.makedirs(os.path.join(output_directory, "3.2_refined_clusters", 'clusters'), exist_ok=True)
        return os.path.join(output_directory, "3.2_refined_clusters", 'chunks'), os.path.join(output_directory, "3.2_refined_clusters", 'clusters')
    elif step == "plm":
        os.makedirs(os.path.join(output_directory, "3.3_final_clusters"), exist_ok=True)
        os.makedirs(os.path.join(output_directory, "3.3_final_clusters", 'clusters'), exist_ok=True)
        return os.path.join(output_directory, "3.3_final_clusters", 'chunks'), os.path.join(output_directory, "3.3_final_clusters", 'clusters')
    else:
        logging.error("Invalid 'step' provided")
        sys.exit(1)


def create_clusters_file(clusters_file, output_directory, step, map_file):

    # Read in the clusters file
    logging.info(f"Reading {step} hits")
    if step == "hmm":
        df = pd.read_csv(clusters_file, skiprows=1, header=None)
        print(df.head())
    elif step == "plm":
        df = pd.read_csv(clusters_file, sep='\t', header=None)
        df[0] = df[0].str.replace('-consensus', '')
        df[1] = df[1].str.replace('-consensus', '')
        df = df[df[10] <= 1e-5]
    else:
        logging.error("Invalid step provided")
        sys.exit(1)
    
    logging.info("Creating single-linkage clusters")
    parent = dict()

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    
    def union(x, y):
        x_root, y_root = find(x), find(y)
        if x_root != y_root:
            parent[y_root] = x_root
    

    mmseqs_clusters_in_data = set(df[0]).union(set(df[1]))
    for cluster_id in mmseqs_clusters_in_data:
        parent[cluster_id] = cluster_id
    
    for src, tgt in zip(df[0], df[1]):
        union(src, tgt)
    
    grouped = defaultdict(set)
    for cluster_id in tqdm(mmseqs_clusters_in_data, desc="Grouping clusters"):
        root = find(cluster_id)
        grouped[root].add(cluster_id)
    
    logging.info(f"Found {len(grouped)} clusters")

    logging.info("Reading MMseqs2 mapping file")
    map_df = pl.read_csv(map_file, separator='\t', has_header=False)
    map_df.columns = ['subcluster_id', 'gene']
    mmseqs_map = defaultdict(list)
    for sub_id, gene in zip(map_df['subcluster_id'], map_df['gene']):
        mmseqs_map[str(sub_id)].append(gene)

    # Track which clusters were included
    all_mmseqs_clusters = set(mmseqs_map.keys())
    used_mmseqs_clusters = set().union(*grouped.values())
    unused_mmseqs_clusters = all_mmseqs_clusters - used_mmseqs_clusters

    logging.info(f"{len(unused_mmseqs_clusters)} clusters had no hits — re-adding them unchanged")

    # Build final clusters_dict
    clusters_dict = defaultdict(list)
    current_cluster_id = 0

    # Add merged clusters
    for cluster_group in grouped.values():
        merged_genes = []
        for cluster in cluster_group:
            merged_genes.extend(mmseqs_map.get(str(cluster), []))
        clusters_dict[current_cluster_id] = merged_genes
        current_cluster_id += 1

    # Add unused clusters as-is
    for mmseqs_cluster in unused_mmseqs_clusters:
        clusters_dict[current_cluster_id] = mmseqs_map[mmseqs_cluster]
        current_cluster_id += 1

    logging.info("Saving refined clusters file")
    clusters_df = pd.DataFrame(
        [(cid, gene) for cid, genes in clusters_dict.items() for gene in genes],
        columns=["cluster_id", "genes"]
    )
    if step == "hmm":
        clusters_df.to_csv(os.path.join(output_directory, "3.2_refined_clusters", "hmm_to_genes.tsv"), sep='\t', index=False, header=False)
    elif step == "plm":
        clusters_df.to_csv(os.path.join(output_directory, "3.3_final_clusters", "plm_to_genes.tsv"), sep='\t', index=False, header=False)

    return clusters_dict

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


def create_chunks(chunks_dir, clusters_dir, size_threshold):
    # Get the size of each cluster file
    file_sizes = {}
    with os.scandir(clusters_dir) as entries:
        for entry in entries:
            file_sizes[entry.name] = entry.stat().st_size
    
    # Sort the files by size
    sorted_files = sorted(file_sizes.items(), key=lambda x: x[1])

    # Create chunks
    total_size = 0
    chunk_num = 0
    chunk_files = []
    for file, size in sorted_files:
        if total_size + size > size_threshold:
            if total_size != 0:
                with open(os.path.join(chunks_dir, f"{chunk_num}.txt"), 'w') as out:
                    for f in chunk_files:
                        out.write(f"{f}\n")
                total_size = 0
                chunk_files = []
                chunk_num += 1
        total_size += size
        file_without_extension = file.split('.')[0]
        chunk_files.append(file_without_extension)
    # Save any leftover files in the last chunk
    if chunk_files:
        with open(os.path.join(chunks_dir, f"{chunk_num}.txt"), 'w') as out:
            for f in chunk_files:
                out.write(f"{f}\n")

def load_reference_clusters(map_path):
    df = pl.read_csv(map_path, separator='\t', has_header=False)
    df.columns = ['cluster_id', 'gene']
    cluster_map = defaultdict(set)
    for cluster_id, gene in zip(df['cluster_id'], df['gene']):
        cluster_map[cluster_id].add(gene)
    return {frozenset(genes): cluster_id for cluster_id, genes in cluster_map.items()}

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--clusters', help='mmseqs cluster fastaish file', required=True)
    parent_parser.add_argument('--proteome', help='proteome fasta file', required=True)
    parent_parser.add_argument('--output-directory', help='output directory', required=True)
    parent_parser.add_argument('--multi-copy', help='whether to include multiple-copy genes or discard them (True / False)', required=True)
    parent_parser.add_argument('--step', help='Which step in the homology detection process are we', required=True)
    parent_parser.add_argument('--map', help='Mapping file to link clusters to genes', required=False)
    parent_parser.add_argument('--plm-map1', help='Mapping file to specifically link plm clusters to genes (plm step only)', required=False)
    parent_parser.add_argument('--plm-map2', help='Mapping file to specifically link mmseqs2 clusters to genes (plm step only)', required=False)
    parent_parser.add_argument('--consensus-input', help='mmseqs2hmm consensus sequence file', required=False)
    parent_parser.add_argument('--consensus-output', help='hmm2plm consensus sequence file', required=False)
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Make the chunks, and clusters folders
    logging.info("Making output folders")
    chunks_dir, clusters_dir = make_output_folders(args.output_directory, args.step)

    # Convert the distance file (steps hmm and plm) to a cluster file
    if args.step == "hmm" or args.step == "plm":
        logging.info("Converting distance file to cluster file")
        clusters_dict = create_clusters_file(args.clusters, args.output_directory, args.step, args.map)
    else:
        logging.info("Reading in the clusters")
        clusters_file = pl.read_csv(args.clusters, separator='\t', has_header=False).rename({"column_1": "cluster_id", "column_2": "gene"})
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
    if args.step == "plm":
        # Go through clusters_dict, removing those that contain < 4 members
        logging.info("Removing clusters with < 4 members and > {max_size} members")
        ok_clusters = [k for k, v in cluster_counter.items() if v >= 4 and v <= max_size]
    else:
        logging.info(f"Removing clusters with > {max_size} members")
        ok_clusters = [k for k, v in cluster_counter.items() if v <= max_size]

    # Iterate through the proteome, writing out each protein to its cluster
    logging.info("Reading proteome")
    name_to_seq = {}
    with open(args.proteome) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq

    ###################
    # Potential symlink ####
    ##################
    # Load reference clusters for deduplication
    mmseqs_clusters = {}
    hmm_clusters = {}
    if args.step in ("hmm", "plm"):
        mmseqs_clusters = load_reference_clusters(args.map if args.step == "hmm" else args.plm_map1)
    if args.step == "hmm":
        if os.path.exists(args.consensus_input):
            consensus_input = args.consensus_input
        else:
            consensus_input = os.path.join(args.output_directory, "3.1_original_clusters", "hmmsearch_chunks", "consensus.fasta")
        with open(consensus_input) as f:
            for name, seq, qual in readfq(f):
                hmm_clusters[name] = seq
    if args.step == "plm":
        hmm_clusters = load_reference_clusters(args.map)

    logging.info("Writing out clusters")
    # New tactic, instead of symlinking the .hmm files, we will open the consensus sequence file, identify the matching consensus sequence, and copy it into the new consensus sequence file
    sequences_to_write = []
    for cluster_key in tqdm(ok_clusters, desc="Writing out clusters"):
        gene_set = frozenset(clusters_dict[cluster_key])

        if args.step == "hmm" and gene_set in mmseqs_clusters:
            # Add the name of the cluster to the list of sequences to write
            sequences_to_write.append(mmseqs_clusters[gene_set])
            continue
        elif args.step == "plm":
            if gene_set in mmseqs_clusters:
                src = os.path.join(args.output_directory, "3.1_original_clusters", "clusters", f"{mmseqs_clusters[gene_set]}.faa")
            elif gene_set in hmm_clusters:
                src = os.path.join(args.output_directory, "3.2_refined_clusters", "clusters", f"{hmm_clusters[gene_set]}.faa")
            else:
                src = None

            if src:
                target = os.path.join(clusters_dir, f"{cluster_key}.faa")
                os.makedirs(os.path.dirname(target), exist_ok=True)
                if not os.path.exists(target):
                    os.symlink(os.path.abspath(src), target)
                continue
        else:
            with open(os.path.join(clusters_dir, f"{cluster_key}.faa"), 'w') as out:
                for gene in clusters_dict[cluster_key]:
                    out.write(f'>{gene}\n{name_to_seq[gene]}\n')
    
    if args.step == "hmm" and len(sequences_to_write) > 0:
        # Remove any sequences that are NOT in the hmm_clusters (Note: the hmm_clusters keys are "{sequence}-consensus")
        # We cannot just do sequences_to_write = [seq for seq in sequences_to_write if seq in hmm_clusters] because the keys are not the same
        sequences_to_write = [seq for seq in sequences_to_write if f"{seq}-consensus" in hmm_clusters]

        print(f"Writing out {len(sequences_to_write)} unchanged cluster sequences to {args.consensus_output}")
        with open(args.consensus_output, 'w') as out:
            for seq in sequences_to_write:
                hmm_name = f"{seq}-consensus"
                out.write(f'>{hmm_name}\n{hmm_clusters[hmm_name]}\n')

    if args.step == "initial" or args.step == "hmm":
        logging.info("Creating chunks")
        create_chunks(chunks_dir, clusters_dir, 5e5)

    logging.info("Finished!")
