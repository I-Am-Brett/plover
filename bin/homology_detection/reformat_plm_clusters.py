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

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--input', help='mmseqs cluster fastaish file', required=True)
    parent_parser.add_argument('--starting-clusters', help='proteome fasta file', required=True)
    parent_parser.add_argument('--output-csv', help='output file', required=True)
    parent_parser.add_argument('--output-clusters', help='output directory', required=True)
    parent_parser.add_argument('--e_threshold', help='output directory', default=1e-7)
    parent_parser.add_argument('--bits_threshold', help='output directory', default=200)
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    logging.info("Reading input file")
    # Read the input tsv (it has no headers but is in the format [query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits])
    df = pl.read_csv(args.input, separator="\t", has_header=False)
    df = df.rename({
        "column_1": "query",
        "column_2": "target",
        "column_11": "evalue",
        "column_12": "bitscore"
    })
    df = df.with_columns(pl.col("evalue").cast(pl.Float64),
                            pl.col("bitscore").cast(pl.Float64))
    df = df.select(["query", "target", "evalue", "bitscore"])

    # Read the starting clusters
    logging.info("Reading starting mmseqs2 clusters")
    starting_clusters = defaultdict(list)
    starting_clusters_df = pl.read_csv(args.starting_clusters, separator="\t", has_header=False)
    starting_clusters_df = starting_clusters_df.rename({'column_1': "cluster", 'column_1': "gene"})
    for row in starting_clusters_df.iter_rows():
        starting_clusters[row[0]].append(row[1])
    
    logging.info("Filtering the PLM cluster df to only significant hits")
    # Filter the df to only include rows where A. query and target are NOT the same, B. evalue is less than the threshold, and C. bits is greater than the threshold
    df = df.filter((pl.col("query") != pl.col("target")) & (pl.col("evalue") < args.e_threshold) & (pl.col("bitscore") > args.bits_threshold))
    # Save the filtered df to a csv file
    df.write_csv(args.output_csv)

    # Remove the evalue and bits columns
    df = df.select(["query", "target"])
    #df = df.rename({0: "query", 1: "target"})

    # In the query and target columns, remove the "-consensus" suffix
    df = df.with_columns(pl.col("query").str.replace("-consensus", ""))
    df = df.with_columns(pl.col("target").str.replace("-consensus", ""))

    # The df items are the starting clusters. I.e.: where the starting clusters are clusters of genes, the df is comparing the clusters as a whole against each-other.
    # We want to perform single-linkage clustering on the df to find clusters of clusters.
    # If they cooccur on the same row, they are in the same super-cluster (via single-linkage clustering).
    # If any clusters don't appear at all in the df, they are still in their own super cluster.
    # We want to label every super cluster numerically.

    logging.info("Performing single-linkage clustering")
    cluster_links = df.iter_rows()
    cluster_to_set = {}
    super_clusters = []

    for a, b in tqdm(cluster_links, desc="Clustering"):
        set_a = cluster_to_set.get(a)
        set_b = cluster_to_set.get(b)

        if set_a and set_b:
            if set_a is not set_b:
                # Merge the two sets
                set_a.update(set_b)
                for item in set_b:
                    cluster_to_set[item] = set_a
                super_clusters.remove(set_b)
        elif set_a:
            set_a.add(b)
            cluster_to_set[b] = set_a
        elif set_b:
            set_b.add(a)
            cluster_to_set[a] = set_b
        else:
            new_set = set([a, b])
            super_clusters.append(new_set)
            cluster_to_set[a] = new_set
            cluster_to_set[b] = new_set
        
    # Add singleton clusters that never appeared in the df
    all_clusters = set(starting_clusters.keys())
    linked_clusters = set(cluster_to_set.keys())
    singleton_clusters = all_clusters - linked_clusters
    for cluster in singleton_clusters:
        super_clusters.append(set([cluster]))
    
    logging.info(f"Found {len(super_clusters)} super clusters")

    # Flatten into cluster_id, gene
    final_clusters = defaultdict(list)
    for cluster_id, cluster in enumerate(super_clusters):
        for c in cluster:
            genes = starting_clusters[c]
            for gene in genes:
                final_clusters[cluster_id].append(gene)
    
    # Convert the final clusters to a dataframe. Every gene is a new line, and the cluster_id repeats for every gene.
    # The dataframe should be in the format cluster_id, gene
    with open(args.output_clusters, 'w') as out:
        for cluster_id, genes in final_clusters.items():
            for gene in genes:
                out.write(f"{cluster_id}\t{gene}\n")