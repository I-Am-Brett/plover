#!/usr/bin/env python3
"""
Speedy cluster-wise gene-tree pruning (parallel across ALL clusters).

- Reads:
  * clusters file (backbone or subclade format)
  * species file (CSV used by make_matrix)
  * gene trees (one Newick per line)
  * gene names file (newline-delimited, same order as gene trees)
- Builds gene presence/absence matrix via your make_matrix()
- For each cluster:
  * Finds genes present in >=1 cluster species
  * Uses pre-indexed leaf buckets (species_base -> [leaf names]) to pick leaves fast
  * Re-parses from cached Newick (cheaper than deepcopy), prunes, writes tree

Writes:
  * pruned trees under {output_genes}/{cluster}/{gene}.tree.pruned
  * one families file per cluster under {output_families}/families_{cluster}.txt

Author: Brett Babec (refactor: single global pool)
License: GPL-3.0
"""

import argparse
import os
import sys
import logging
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import itertools

import pandas as pd
import numpy as np
from tqdm import tqdm

try:
    import ete3
except Exception as e:
    print("Error: ete3 is required. Install via `pip install ete3`.", file=sys.stderr)
    raise

# your function that returns a DataFrame: genes x species with 0/1
from make_gene_matrix import make_matrix


# ------------------------------ utils ------------------------------

def strip_all_extensions(filename: str) -> str:
    base = filename
    while True:
        base, ext = os.path.splitext(base)
        if ext == "":
            break
    return base


def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)


# ------------------------------ indexing ------------------------------

def index_genes(gene_names_path: str, gene_newicks_path: str, leaf_split_char: str = "_"):
    """
    Build two indices without retaining full Tree objects:
      - all_gene_newick: gene -> newick string
      - gene_leaves_by_species: gene -> {species_base: [leaf1, leaf2, ...]}
    """
    all_gene_newick = {}
    gene_leaves_by_species = {}

    with open(gene_names_path, "r") as names_fh, open(gene_newicks_path, "r") as newick_fh:
        iterator = zip(names_fh, newick_fh)
        for name_line, newick_line in tqdm(iterator, desc="Indexing genes", unit="gene"):
            gene_name = strip_all_extensions(name_line.strip())
            newick = newick_line.strip()
            if not newick:
                continue

            all_gene_newick[gene_name] = newick

            # parse once to get leaves and bucket by species base
            t = ete3.Tree(newick, format=1)
            leaves = t.get_leaf_names()
            buckets = defaultdict(list)
            for leaf in leaves:
                sp = leaf.split(leaf_split_char, 1)[0]
                buckets[sp].append(leaf)
            gene_leaves_by_species[gene_name] = dict(buckets)

    return all_gene_newick, gene_leaves_by_species


# ------------------------------ pruning core ------------------------------

def leaves_to_keep_for_cluster(species_bucket_map: dict, cluster_species: set) -> list:
    """
    species_bucket_map: {species_base: [leaf, leaf, ...]}
    cluster_species: set of species_base to keep
    Returns: list of leaf names to keep (may be empty)
    """
    if not species_bucket_map:
        return []
    # concatenate a handful of short lists; no O(total_leaves) membership scans
    return list(itertools.chain.from_iterable(species_bucket_map.get(sp, ()) for sp in cluster_species))


def prune_from_newick(newick_str: str, keep_leaves: list, out_path: str):
    t = ete3.Tree(newick_str, format=1)
    t.prune(keep_leaves)
    t.write(outfile=out_path)


def prune_and_write_worker(args):
    """
    Worker-friendly, no globals. Returns 1 if a tree was written, else 0.
    args = (gene, newick, species_bucket_map, cluster_species_list, outdir, min_tips)
    """
    gene, newick, species_bucket_map, cluster_species_list, outdir, min_tips = args
    cluster_species_set = set(cluster_species_list)
    keep = leaves_to_keep_for_cluster(species_bucket_map, cluster_species_set)
    if len(keep) < min_tips:
        return 0
    out_path = os.path.join(outdir, f"{gene}.tree.pruned")
    prune_from_newick(newick, keep, out_path)
    return 1


# ------------------------------ I/O helpers ------------------------------

def read_species_clusters(clusters_csv: str, partition_type: str) -> dict:
    """
    Returns dict: cluster_name -> [species_base, ...]
    - backbone: expects columns 'cluster_id' and 'representative'
    - subclades: no header; names=['subclade','genome']
    """
    species = defaultdict(list)
    if partition_type == "backbone":
        clusters = pd.read_csv(clusters_csv)
        for _, row in clusters.iterrows():
            cluster_name, genome_name = row["cluster_id"], row["representative"]
            species[str('backbone')].append(str(genome_name))
    else:
        clusters = pd.read_csv(clusters_csv, header=None, names=["subclade", "genome"])
        for _, row in clusters.iterrows():
            species[str(row["subclade"])].append(str(row["genome"]))
    return species


def genes_present_in_cluster(matrix: pd.DataFrame, cluster_species: set) -> list:
    """
    Fast: don’t copy the whole matrix — mask the columns and any(axis=1).
    matrix: genes x species (0/1)
    """
    cols_mask = matrix.columns.isin(list(cluster_species))
    if not np.any(cols_mask):
        return []
    # any presence across selected species
    return matrix.index[matrix.loc[:, cols_mask].any(axis=1)].tolist()


def write_families_files(output_genes_dir: str, output_families_dir: str, valid_clusters: set):
    ensure_dir(output_families_dir)
    for folder in os.listdir(output_genes_dir):
        if folder not in valid_clusters:
            continue
        folder_path = os.path.join(output_genes_dir, folder)
        if not os.path.isdir(folder_path):
            continue
        gene_trees = [
            os.path.join(folder_path, g)
            for g in os.listdir(folder_path)
            if g.endswith(".tree.pruned")
        ]
        if not gene_trees:
            continue
        fam_path = os.path.join(output_families_dir, f"families_{folder}.txt")
        with open(fam_path, "w") as fh:
            fh.write("[FAMILIES]\n")
            for i, gene in enumerate(gene_trees):
                fh.write(f"- family_{i}\n")
                fh.write(f"starting_gene_tree = {gene}\n")


# ------------------------------ main ------------------------------

def main():
    ap = argparse.ArgumentParser(description="Fast copy+prune gene trees per cluster.")
    ap.add_argument("--clusters", required=True, type=str, help="Clusters CSV.")
    ap.add_argument("--species", required=True, type=str, help="Path passed to make_matrix (species list/order file).")
    ap.add_argument("--genes", required=True, type=str, help="Gene trees file (one Newick per line).")
    ap.add_argument("--genes-key", required=True, type=str, help="Gene names file (newline-delimited, same order as --genes).")
    ap.add_argument("--type", required=True, choices=["backbone", "subclades"], help="Partition mode.")
    ap.add_argument("--output-families", required=True, type=str, help="Output dir for families files.")
    ap.add_argument("--output-genes", required=True, type=str, help="Output dir for pruned trees (per-cluster subdirs).")
    ap.add_argument("--min-tips", type=int, default=4, help="Write pruned tree only if it has at least this many leaves (default 4).")
    ap.add_argument("--workers", type=int, default=1, help="Parallel workers for pruning (pass 1 to keep it serial).")
    ap.add_argument("--log-level", type=str, default="INFO", help="Logging level (DEBUG, INFO, WARNING, ERROR)")
    args = ap.parse_args()

    # Logging
    level = getattr(logging, args.log_level.upper(), logging.INFO)
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s: %(message)s",
        datefmt="%Y/%m/%d %I:%M:%S %p",
    )

    # Build matrix (genes x species, 0/1)
    logging.info("Building gene presence/absence matrix…")
    matrix, nucleotides = make_matrix(args.genes, args.genes_key, args.species)

    # Load clusters
    species_by_cluster = read_species_clusters(args.clusters, args.type)
    cluster_names = list(species_by_cluster.keys())
    logging.info(f"Loaded {len(cluster_names)} clusters.")

    # Index genes once, no Tree copies
    logging.info("Indexing gene trees and bucketing leaves by species…")
    all_gene_newick, gene_leaves_by_species = index_genes(args.genes_key, args.genes)

    # Output dirs
    ensure_dir(args.output_genes)
    ensure_dir(args.output_families)

    # ---------------- Global task build (across ALL clusters) ----------------
    tasks = []
    per_cluster_counts = {}

    for cluster in tqdm(cluster_names, desc="Scanning clusters"):
        cluster_outdir = os.path.join(args.output_genes, str(cluster))
        ensure_dir(cluster_outdir)

        cluster_species_list = list(species_by_cluster[cluster])
        cluster_species_set = set(cluster_species_list)
        genes_to_use = genes_present_in_cluster(matrix, cluster_species_set)
        per_cluster_counts[cluster] = len(genes_to_use)

        for g in genes_to_use:
            g = str(g)
            newick = all_gene_newick.get(g)
            buckets = gene_leaves_by_species.get(g)
            if not newick or not buckets:
                continue
            tasks.append((g, newick, buckets, cluster_species_list, cluster_outdir, args.min_tips))

    total_tasks = len(tasks)
    logging.info(f"Prepared {total_tasks} prune tasks across {len(cluster_names)} clusters.")

    # ---------------- Execute (single pool for everything) ----------------
    written = 0
    if args.workers > 1 and total_tasks:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for ok in tqdm(ex.map(prune_and_write_worker, tasks, chunksize=64),
                           total=total_tasks, desc="Pruning all clusters"):
                written += ok
    else:
        for t in tqdm(tasks, total=total_tasks, desc="Pruning (serial)"):
            written += prune_and_write_worker(t)

    logging.info(f"Wrote {written} pruned trees total.")

    # Families files
    logging.info("Writing families files…")
    write_families_files(args.output_genes, args.output_families, set(cluster_names))
    logging.info("All done.")


if __name__ == "__main__":
    main()
