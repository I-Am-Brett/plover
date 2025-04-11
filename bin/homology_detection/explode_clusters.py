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
    # Create network of significantly similar clusters
    logging.info("Creating network of significantly similar clusters")
    G = nx.Graph()
    if step == "hmm":
        blast_df = pd.read_csv(clusters_file)
    elif step == "plm":
        blast_df = pd.read_csv(clusters_file, sep='\t', header=None)
        # Edit first two columns to get rid of -consensus at the end
        blast_df[0] = blast_df[0].str.replace('-consensus', '')
        blast_df[1] = blast_df[1].str.replace('-consensus', '')
        # Edit the df to get rid of rows where the E-value (11th column) is greater than 1e-5
        blast_df = blast_df[blast_df[10] <= 1e-5]
    else:
        logging.error("Invalid 'step' provided")
        sys.exit(1)
    for _, row in blast_df.iterrows():
        G.add_edge(row[0], row[1])
    clusters = list(nx.connected_components(G))

    logging.info("Creating dictionary of cluster_id --> genes")
    # Create a dictionary of cluster_id -> subclusters
    original_clusters_dict = defaultdict(list)
    for cluster_id, cluster in enumerate(tqdm(clusters), desc="Creating clusters dictionary"):
        for subcluster in cluster:
            original_clusters_dict[cluster_id].append(subcluster)
    
    # Load the mapping file
    mapping_df = pl.read_csv(map_file, separator='\t', has_header=False)
    mapping_df.columns = ['subcluster_id', 'gene']
    # Make sure the subcluster_id is a string
    mapping_df = mapping_df.with_columns([pl.col('subcluster_id').cast(pl.Utf8)])

    # Create a dictionary of cluster_id -> genes (using the mapping file to connect subclusters to genes)
    clusters_dict = defaultdict(list)
    for cluster_id, subcluster, in tqdm(original_clusters_dict.items(), desc="Mapping from current clusters dictionary to OG mmseqs2 clusters"):
        if step == "hmm":
            genes = mapping_df.filter(pl.col('subcluster_id').is_in(subcluster))['gene'].to_list()
        elif step == "plm":
            # The subcluster / genes are both integers, so "is_in" doesn't work
            genes = mapping_df.filter(pl.col('subcluster_id').is_in(subcluster))['gene'].to_list()
        
        clusters_dict[cluster_id].extend(genes)
    
    # From the initial step to the hmm step, we might accidentally lose some "singletons" (genes that are not in any of the hmm clusters). We want to find any of the genes in the mapping file that are not in the clusters_dict and add them to new clusters
    # Create a set of all genes in the mapping file
    all_genes = set(mapping_df['gene'].to_list())
    # Create a set of all genes in the clusters_dict
    all_cluster_genes = set()
    for cluster_id, genes in tqdm(clusters_dict.items(), desc = "Identifying all genes in clusters_dict"):
        all_cluster_genes.update(genes)
    # Find the genes that are in the mapping file but not in the clusters_dict
    missing_genes = all_genes - all_cluster_genes
    # Create a new cluster for each missing gene
    for gene in tqdm(missing_genes, desc = "Adding missing genes to clusters_dict"):
        clusters_dict[len(clusters_dict)].append(gene)
    
    logging.info("Writing out the new clusters mapping")
    # Create a dataframe from the clusters_dict and save it to file
    clusters_df = pd.DataFrame(list(clusters_dict.items()), columns=['cluster_id', 'genes'])
    clusters_df = clusters_df.explode('genes')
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
    if args.step == "plm":
        # Go through clusters_dict, removing those that contain < 4 members
        logging.info("Removing clusters with < 4 members")
        ok_clusters = [k for k, v in cluster_counter.items() if v >= 4]
    else:
        # Remove clusters with > (number of species * 6) members
        species = set()
        for cluster in clusters_dict.keys():
            for gene in clusters_dict[cluster]:
                species.add(gene.split('_')[0])
        species_count = len(species)
        max_size = species_count * 6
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

        if args.step == "plm":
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

        with open(os.path.join(clusters_dir, f"{cluster_key}.faa"), 'w') as out:
            for gene in clusters_dict[cluster_key]:
                out.write(f'>{gene}\n{name_to_seq[gene]}\n')
    
    if args.step == "hmm" and len(sequences_to_write) > 0:
        print(sequences_to_write)
        with open(args.consensus_output, 'w') as out:
            for seq in sequences_to_write:
                hmm_name = f"{seq}-consensus"
                out.write(f'>{hmm_name}\n{hmm_clusters[hmm_name]}\n')

    if args.step == "initial" or args.step == "hmm":
        logging.info("Creating chunks")
        create_chunks(chunks_dir, clusters_dir, 1e5)

    logging.info("Finished!")
