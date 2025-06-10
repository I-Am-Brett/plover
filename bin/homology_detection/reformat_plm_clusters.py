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
from collections import defaultdict, deque
import pandas as pd
from tqdm import tqdm

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--input', help='plm clusters output', required=True)
    parent_parser.add_argument('--starting-clusters', help='mmseqs2 cluster file', required=True)
    parent_parser.add_argument('--blast', help='BLAST outfmt 6 TSV', required=False)
    parent_parser.add_argument('--output-csv', help='output file', required=True)
    parent_parser.add_argument('--output-clusters', help='output directory', required=True)
    parent_parser.add_argument('--e-threshold', help='E-value threshold', default=1e-7, type=float)
    parent_parser.add_argument('--bits-threshold', help='Bitscore threshold', default=800, type=float)
    parent_parser.add_argument('--trace-rep', help='Trace and explain clustering path of this MMseqs2 rep (also a gene name)', required=False)
    parent_parser.add_argument('--trace-connection', nargs=2, help='Trace how these two reps were connected')
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    logging.info("Reading PLM cluster links")
    df = pl.read_csv(args.input, separator="\t", has_header=False)
    df = df.rename({
        "column_1": "query",
        "column_2": "target",
        "column_11": "evalue",
        "column_12": "bitscore"
    })
    df = df.with_columns(
        pl.col("evalue").cast(pl.Float64),
        pl.col("bitscore").cast(pl.Float64)
    ).select(["query", "target", "evalue", "bitscore"])

    logging.info("Reading starting MMseqs2 clusters")
    starting_clusters = defaultdict(list)
    starting_clusters_df = pl.read_csv(args.starting_clusters, separator="\t", has_header=False)
    starting_clusters_df = starting_clusters_df.rename({'column_1': "cluster", 'column_2': "gene"})
    for row in starting_clusters_df.iter_rows():
        starting_clusters[row[0]].append(row[1])

    logging.info("Filtering PLM links")
    df = df.filter(
        (pl.col("query") != pl.col("target")) &
        (pl.col("evalue") < args.e_threshold) &
        (pl.col("bitscore") > args.bits_threshold)
    ).select(["query", "target", "evalue", "bitscore"])
    df.write_csv(args.output_csv)

    logging.info("Building initial PLM superclusters")
    cluster_links = df.iter_rows()
    cluster_to_set = {}
    super_clusters = []

    for a, b, c, d in tqdm(cluster_links, desc="Clustering"):
        set_a = cluster_to_set.get(a)
        set_b = cluster_to_set.get(b)

        if set_a and set_b:
            if set_a is not set_b:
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

    all_clusters = set(starting_clusters.keys())
    linked_clusters = set(cluster_to_set.keys())
    singleton_clusters = all_clusters - linked_clusters
    for cluster in singleton_clusters:
        super_clusters.append(set([cluster]))

    logging.info(f"Initial PLM superclusters: {len(super_clusters)}")

    refined_super_clusters = []
    blast_adj = defaultdict(set)
    blast_df = None

    if args.blast:
        logging.info("Reading and indexing BLAST similarity")
        blast_df = pd.read_csv(args.blast, sep="\t", header=None)
        blast_df.columns = ["query", "target", "pident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend", "evalue", "bitscore"]
        blast_df = blast_df[["query", "target", "evalue", "bitscore", "pident"]]
        blast_df = blast_df[
            (blast_df["bitscore"] > 50) &
            (blast_df["pident"] > 30.0) &
            (blast_df["query"] != blast_df["target"])
        ]

        for _, row in blast_df.iterrows():
            a, b = row["query"], row["target"]
            blast_adj[a].add(b)
            blast_adj[b].add(a)

        logging.info("Refining superclusters via COMPLETE linkage")
        for reps in tqdm(super_clusters, desc="Refining"):
            reps = list(reps)
            n = len(reps)
            seen = set()

            for i in range(n):
                a = reps[i]
                if a in seen:
                    continue
                component = {a}
                for j in range(n):
                    if i == j:
                        continue
                    b = reps[j]
                    if b in seen:
                        continue
                    # Check if every member in component connects to b
                    if all(b in blast_adj.get(x, set()) for x in component):
                        # Check if b connects back to all in component (undirected safety)
                        if all(x in blast_adj.get(b, set()) for x in component):
                            component.add(b)
                seen.update(component)
                refined_super_clusters.append(component)
    else:
        logging.info("No BLAST file provided — skipping refinement")
        refined_super_clusters = super_clusters

    logging.info(f"Refined superclusters: {len(refined_super_clusters)}")

    final_clusters = defaultdict(list)
    for cluster_id, cluster in enumerate(refined_super_clusters):
        for rep in cluster:
            for gene in starting_clusters.get(rep, []):
                final_clusters[cluster_id].append(gene)

    with open(args.output_clusters, 'w') as out:
        for cluster_id, genes in final_clusters.items():
            for gene in genes:
                out.write(f"{cluster_id}\t{gene}\n")

    if args.trace_connection:
        source, target = args.trace_connection
        logging.info(f"Tracing connection path from {source} to {target}")

        # Find which cluster source and target belong to
        cluster_map = {}
        for cluster in refined_super_clusters:
            for rep in cluster:
                cluster_map[rep] = cluster

        if source not in cluster_map or target not in cluster_map:
            logging.warning("One or both reps are not in any final cluster.")
        elif cluster_map[source] != cluster_map[target]:
            logging.warning("Source and target are not in the same cluster.")
        else:
            # Restrict to only edges between members of the same cluster
            valid_nodes = cluster_map[source]
            subgraph_adj = defaultdict(set)
            for node in valid_nodes:
                subgraph_adj[node] = blast_adj[node] & valid_nodes

            prev = {source: None}
            queue = deque([source])
            found = False

            while queue:
                current = queue.popleft()
                if current == target:
                    found = True
                    break
                for neighbor in subgraph_adj[current]:
                    if neighbor not in prev:
                        prev[neighbor] = current
                        queue.append(neighbor)

            trace_path_file = f"{args.output_clusters}.trace_path_{source}_to_{target}.txt"
            with open(trace_path_file, 'w') as f:
                if not found:
                    logging.warning(f"No path found between {source} and {target}.")
                    f.write(f"No path found between {source} and {target}.\n")
                else:
                    path = []
                    node = target
                    while node is not None:
                        path.append(node)
                        node = prev[node]
                    path.reverse()

                    f.write(f"Path from {source} to {target}:\n")
                    f.write(" → ".join(path) + "\n\n")
                    for i in range(len(path) - 1):
                        a, b = path[i], path[i+1]
                        match = blast_df[((blast_df["query"] == a) & (blast_df["target"] == b)) |
                                        ((blast_df["query"] == b) & (blast_df["target"] == a))]
                        if match.empty:
                            f.write(f"{a} merged with {b} (no BLAST record found)\n")
                        else:
                            row = match.iloc[0]
                            f.write(f"{a} merged with {b} (bitscore={row['bitscore']}, evalue={row['evalue']}, pident={row['pident']})\n")