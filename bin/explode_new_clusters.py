#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import pandas as pd
import networkx as nx
from scipy.cluster.hierarchy import single
import numpy as np
import argparse
import os
import polars as pl
from collections import defaultdict
import shutil
from tqdm import tqdm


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

#Parse arguments
parser = argparse.ArgumentParser(description='Cluster sequences based on BLAST output.')
#parser.add_argument('--hhsearches', type=str, help='Path to the hhsearch results folder.')
#parser.add_argument('--orthology', type=str, help='Path to the mmseqs2 cluster file.')
#parser.add_argument('--output-folder', type=str, help='Path to the output directory.')
#parser.add_argument('--proteome', type=str, help='Path to the proteome file.')
#parser.add_argument('--output-clusters', type=str, help='Path to the output clusters file.')
parser.add_argument('--multi-copy', type=str, help='Whether to include multiple-copy genes or discard them (True / False).')
parser.add_argument('--working-directory', type=str, help='Path to the working directory.')
parser.add_argument('--cleanup', type=bool, help='Whether to delete the intermediate files.')
args = parser.parse_args()

hhsearch_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.5_hhsearch")
chunk_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.0_chunks")
original_cluster_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.1_original_clusters")
aligned_cluster_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.2_aligned_clusters")
hhmakes_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.3_hhmakes")
hh_db_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/3.4_ffindex")

orthology_file = os.path.join(args.working_directory, "2_shared_genes_detection/orthology_cluster.tsv")
proteome_file = os.path.join(args.working_directory, "1_proteomes.fasta")

temp_concat_file = os.path.join(args.working_directory, "3_all_shared_genes_seqs/tmp_bulk_hhsearch.tsv")

output_hhsearches = os.path.join(args.working_directory, "3_all_shared_genes_seqs/all_hhsearches.tsv")
output_clusters_file = os.path.join(args.working_directory, "3_all_shared_genes_seqs/refined_clusters_file.tsv")
output_clusters_folder = os.path.join(args.working_directory, "3_all_shared_genes_seqs/refined_clusters")

# Step One: concatenate all hhr files in the input directory to a single .csv file
# Step Two: Filter the concatenated file to only include hits with an e-value < 1e-10
all_files = os.listdir(hhsearch_folder)
hhr_files = [file for file in tqdm(all_files) if file.endswith('.hhr')]

with open(os.path.join(output_hhsearches), "w") as outfile:
    # Write the header
    outfile.write("query\ttarget\n")
    #for file in tqdm(hhr_files, desc="Concatenating and filtering hhr files"):
    for i in tqdm(hhr_files, desc="Concatenating and filtering hhr files"):
        with open(os.path.join(hhsearch_folder, i), "r") as f:
            for line in f:
                outfile.write(line)
print("Concatenated and filtered hhr files")

# Step Three: Create a graph and cluster
blast_df = pd.read_csv(output_hhsearches, sep='\t')
G = nx.Graph()
for _, row in blast_df.iterrows():
    G.add_edge(row['query'], row['target'])
print("Created graph")

# Get connected components (clusters)
clusters = list(nx.connected_components(G))
print("Got connected components")

# Populate cluster_dict with all members of each cluster
cluster_dict = defaultdict(list)
for cluster_id, cluster in enumerate(clusters):
    for mmseqs2_cluster in cluster:
        cluster_dict[cluster_id].append(mmseqs2_cluster) 
print("Populated cluster_dict")

# Save a copy of the cluster_dict for troubleshooting
# with open(os.path.join(args.working_directory, 'cluster_dict.tsv'), 'w') as out:
#     for cluster_id, mmseqs2_cluster in cluster_dict.items():
#         out.write(f'{cluster_id}\t{mmseqs2_cluster}\n')


# Step Four: Load the mmseqs2 cluster file
original_clusters = pl.read_csv(orthology_file, separator='\t')
print("Loaded mmseqs2 cluster file")
original_clusters.columns = ['mmseqs2_group', 'gene']
# Go through the clusters_dict and replace the mmseqs2_cluster with the matching gene/s
final_clusters = defaultdict(list)
for cluster_id, mmseqs2_cluster in cluster_dict.items():
    genes = original_clusters.filter(pl.col('mmseqs2_group').is_in(mmseqs2_cluster))['gene'].to_list()
    # if len(genes) > 2:
    #     print(f"Cluster {cluster_id} has more than 2 genes: {genes}")
    final_clusters[cluster_id].extend(genes)
print("Replaced mmseqs2 clusters with genes")

# Save a copy of the final_clusters for troubleshooting
# with open(os.path.join(args.working_directory, 'final_clusters.tsv'), 'w') as out:
#     for cluster_id, genes in final_clusters.items():
#         out.write(f'{cluster_id}\t{genes}\n')


# Step Five: identify multi-copy clusters and remove them / remove clusters that contain < 4 members
clusters_df = pd.DataFrame(list(final_clusters.items()), columns=['cluster_id', 'genes'])
clusters_df['species'] = clusters_df['genes'].apply(lambda x: [gene.split('_')[0] for gene in x])
clusters_df['member_count'] = clusters_df['genes'].apply(len)
to_remove = set(clusters_df.loc[clusters_df['member_count'] >= 4, 'cluster_id'])
# if str(args.multi_copy) == 'False':
#     for _, row in clusters_df.iterrows():
#         cluster_id = row['cluster_id']
#         species_list = row['species']
#         if any(species_list.count(species) > 1 for species in species_list):
#             to_remove.add(cluster_id)
print("Identified multi-copy clusters")

rep_to_members = {}
# Print the first 5 rows
for __, row in clusters_df.iterrows():
    rep = row['cluster_id']
    members = row['genes']
    if rep in to_remove:
        if rep not in rep_to_members:
            rep_to_members[rep] = []
        for member in members:
            rep_to_members[rep].append(member)
print("Removed multi-copy clusters")

# Step six: read in the proteome file
name_to_seq = {}
with open(proteome_file) as f:
    for name, seq, qual in readfq(f):
        name_to_seq[name] = seq
print("Read in the proteome file")

# Step six: write to file
os.makedirs(os.path.join(output_clusters_folder), exist_ok=True)
for rep, members in rep_to_members.items():
    with open(os.path.join(output_clusters_folder, f'{rep}.faa'), 'w') as out:
        for member in members:
            out.write(f'>{member}\n{name_to_seq[member]}\n')
print("Wrote to file")

# Step seven: save the clusters_df to a file
# Delete the species and member_count columns
# Convert the genes column so there is one gene per row
clusters_df = clusters_df.drop(columns=['species', 'member_count'])
clusters_df = clusters_df.explode('genes')
# Append .faa to the cluster_id column
clusters_df.to_csv(os.path.join(output_clusters_file), index=False, header=False, sep='\t')

# Step Eight: Delete the extra files
# if str(args.cleanup) == "True":
#     if os.path.exists(hhsearch_folder):
#         shutil.rmtree(hhsearch_folder)
#     if os.path.exists(chunk_folder):
#         shutil.rmtree(chunk_folder)
#     if os.path.exists(original_cluster_folder):
#         shutil.rmtree(original_cluster_folder)
#     if os.path.exists(aligned_cluster_folder):
#         shutil.rmtree(aligned_cluster_folder)
#     if os.path.exists(hhmakes_folder):
#         shutil.rmtree(hhmakes_folder)
#     if os.path.exists(hh_db_folder):
#         shutil.rmtree(hh_db_folder)