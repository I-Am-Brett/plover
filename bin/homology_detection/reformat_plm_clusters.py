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
import csv
import polars as pl
from collections import defaultdict, deque
import pandas as pd
from tqdm import tqdm
from Bio import SeqIO

MIN_HMM_SEQ_SCORE = 10
MAX_HMM_SEQ_EVALUE = 1e-6
# Raised from 0.35 after the Duplodnaviria run: at 0.35 single-linkage chained 232,595 mmseqs2
# clusters into one family of 2,229,883 genes (31% of all proteins, 91,542 of 91,715 genomes).
# Reciprocal coverage is the only effective lever -- seq_score and E-value barely move it. The
# collapse is a percolation transition, not a gradient: the largest family spans 232,595 /
# 170,943 / 87,026 / 1 clusters at coverage 0.35 / 0.50 / 0.60 / 0.70. At 0.70 the largest
# family is a single unmerged mmseqs2 cluster. Cost is species connectivity: disjoint species
# sets go 3 -> 11 -> 16 at 0.35 / 0.60 / 0.70, against an mmseqs2-only floor of 28.
MIN_RECIPROCAL_COVERAGE = 0.70

def extract_fasta_subset(proteome_path, gene_ids, output_path):
    with open(proteome_path) as handle:
        records = SeqIO.parse(handle, "fasta")
        selected = [rec for rec in records if rec.id in gene_ids]
    SeqIO.write(selected, output_path, "fasta")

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


def gene_to_species(gene_id):
    """Extract species from {species}_{gene}. If no underscore, return full id."""
    if "_" in gene_id:
        return gene_id.split("_", 1)[0]
    return gene_id

def parse_hmmsearch_hit(line):
    fields = line.strip().split(maxsplit=22)
    if len(fields) >= 23:
        try:
            return {
                "target": fields[0],
                "query": fields[3],
                "seq_E": float(fields[6]),
                "seq_score": float(fields[7]),
                "tlen": float(fields[2]),
                "qlen": float(fields[5]),
                "hmm_from": float(fields[15]),
                "hmm_to": float(fields[16]),
                "ali_from": float(fields[17]),
                "ali_to": float(fields[18]),
                "hit_format": "domtblout",
            }
        except ValueError:
            return None

    fields = line.strip().split(maxsplit=18)
    if len(fields) >= 19:
        try:
            return {
                "target": fields[0],
                "query": fields[2],
                "seq_E": float(fields[4]),
                "seq_score": float(fields[5]),
                "tlen": None,
                "qlen": None,
                "hmm_from": None,
                "hmm_to": None,
                "ali_from": None,
                "ali_to": None,
                "hit_format": "tblout",
            }
        except ValueError:
            return None

    return None

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--input', help='plm clusters output', required=False)
    parent_parser.add_argument('--species', help='species list file', required=False)
    parent_parser.add_argument('--starting-clusters', help='mmseqs2 cluster file', required=True)
    parent_parser.add_argument('--output-csv', help='output file', required=True)
    parent_parser.add_argument('--output-dir', help='output directory', required=False)
    parent_parser.add_argument('--output-clusters', help='output clusters file', required=False)
    parent_parser.add_argument('--analysis-type', type=str, required=True, help='What type of analysis to perform')
    parent_parser.add_argument('--proteome', type=str, help='Full proteome fasta file', required=False)
    args = parent_parser.parse_args()

    logging.basicConfig(level="INFO", format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    if args.analysis_type == 'evaluate_plm':


        logging.info("Reading PLM cluster links")
        df = pl.read_csv(args.input, separator="\t", has_header=False)
        df = df.rename({"column_1": "query", "column_2": "target", "column_11": "evalue", "column_12": "bitscore"})
        #df = df.rename({"column_1": "query", "column_2": "target", "column_3": "evalue", "column_4": "bitscore"})
        df = df.with_columns(
            pl.col("evalue").cast(pl.Float64),
            pl.col("bitscore").cast(pl.Float64)
        ).select(["query", "target", "evalue", "bitscore"])

        df = df.filter(
            (pl.col("query") != pl.col("target")) &
            (pl.col("evalue") < 1e-8) &
            (pl.col("bitscore") > 200)
        )
        os.makedirs(os.path.dirname(args.output_csv), exist_ok=True)
        df.write_csv(args.output_csv)

        logging.info("Reading MMseqs2 clusters")
        starting_clusters = defaultdict(list)
        df_clusters = pl.read_csv(args.starting_clusters, separator="\t", has_header=False).rename({"column_1": "cluster", "column_2": "gene"})
        for row in df_clusters.iter_rows():
            starting_clusters[row[0]].append(row[1])

        # logging.info("Clustering PLM links")
        # cluster_links = df.iter_rows()
        # cluster_to_set = {}
        # super_clusters = []

        # for a, b, *_ in tqdm(cluster_links, desc="Clustering"):
        #     set_a = cluster_to_set.get(a)
        #     set_b = cluster_to_set.get(b)

        #     if set_a and set_b and set_a != set_b:
        #         set_a.update(set_b)
        #         for x in set_b:
        #             cluster_to_set[x] = set_a
        #         super_clusters.remove(set_b)
        #     elif set_a:
        #         set_a.add(b)
        #         cluster_to_set[b] = set_a
        #     elif set_b:
        #         set_b.add(a)
        #         cluster_to_set[a] = set_b
        #     else:
        #         new = {a, b}
        #         super_clusters.append(new)
        #         cluster_to_set[a] = new
        #         cluster_to_set[b] = new

        # all_clusters = set(starting_clusters.keys())
        # linked_clusters = set(cluster_to_set.keys())
        # singleton_clusters = all_clusters - linked_clusters
        # #for cluster in singleton_clusters:
        # #    super_clusters.append({cluster})

        # logging.info(f"Total superclusters: {len(super_clusters)}")

        # #merged_superclusters = [sc for sc in super_clusters if len(sc) > 1]

        # # === host-only filter step ===
        # # keep only superclusters that include at least one non-host species across all their genes
        # kept_superclusters = []
        # dropped = 0
        # for sc in super_clusters:
        #     # collect species present in this supercluster via underlying gene IDs
        #     species_in_sc = set()
        #     for mmseqs_id in sc:
        #         for gene_id in starting_clusters.get(mmseqs_id, []):
        #             species_in_sc.add(gene_to_species(gene_id))

        #     # if every species is a host, drop; else keep
        #         dropped += 1
        #     else:
        #         kept_superclusters.append(sc)

        logging.info("Clustering PLM links via DSU")

        parent = {}
        size = {}

        def find(x):
            # path compression
            # initialize lazily
            if x not in parent:
                parent[x] = x
                size[x] = 1
                return x
            # compress
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra == rb:
                return
            # union by size
            if size[ra] < size[rb]:
                ra, rb = rb, ra
            parent[rb] = ra
            size[ra] += size[rb]

        # consume edges
        for a, b, *_ in tqdm(df.iter_rows(), desc="Clustering"):
            if a != b:  # optional: skip self-loops
                union(a, b)

        # build components
        components = defaultdict(set)
        # include all nodes, even isolated ones
        for node in tqdm(starting_clusters.keys(), desc="Building components"):
            root = find(node)  # initializes unseen singletons too
            components[root].add(node)

        super_clusters = list(components.values())
        logging.info(f"Total superclusters (including singletons): {len(super_clusters)}")
        super_clusters = [sc for sc in super_clusters if len(sc) > 1]
        logging.info(f"Total superclusters (excluding singletons): {len(super_clusters)}")

        # name_to_seq = {}
        # with open(args.proteome) as f:
        #     for name, seq, qual in readfq(f):
        #         name_to_seq[name] = seq

        os.makedirs(os.path.join(args.output_dir), exist_ok=True)
        with open(os.path.join(args.output_dir, 'supercluster_map.csv'), 'w') as out_csv:
            for idx, supercluster in enumerate(tqdm(super_clusters, desc="Writing superclusters")):
                #hmm_dir = os.path.join(args.output_dir, f"{idx}/unaligned")
                #os.makedirs(hmm_dir, exist_ok=True)
                for mmseqs2_id in supercluster:
                    # genes = starting_clusters.get(mmseqs2_id, [])
                    # out_fasta = os.path.join(hmm_dir, f"{mmseqs2_id}.faa")
                    # with open(out_fasta, 'w') as out_f:
                    #     for gene in genes:
                    #         if gene in name_to_seq:
                    #             out_f.write(f">{gene}\n{name_to_seq[gene]}\n")
                    out_csv.write(f"{idx},{mmseqs2_id}\n")

    elif args.analysis_type == 'evaluate_hmms':
        logging.info("Reading MMseqs2 clusters")
        df_clusters = pl.read_csv(args.starting_clusters, separator="\t", has_header=False).rename({"column_1": "cluster", "column_2": "gene"})
        cluster_to_genes = defaultdict(list)
        for row in df_clusters.iter_rows():
            cluster_to_genes[row[0]].append(row[1])
        del df_clusters

        merged_ids = set()
        supercluster_map = defaultdict(list)
        super_map_file = os.path.join(args.output_dir, 'supercluster_map.csv')
        with open(super_map_file) as f:
            for line in f:
                sid, cid = line.strip().split(',')
                supercluster_map[int(sid)].append(cid)
                merged_ids.add(cid)

        # --- Streaming HMM refinement -------------------------------------------------
        # This used to append every parsed hmmsearch hit to a list and build one pandas
        # DataFrame before filtering. That does not scale: supercluster 0 of the
        # Duplodnaviria set emits ~82M domtblout rows (~14 GB), which is ~40 GB in the
        # intermediate list of dicts alone -- before pd.DataFrame doubles the peak -- and
        # only ~7% of rows survive the score/E-value/coverage filters. It also used
        # df.apply(..., axis=1) to canonicalise pairs, which builds a Series per row.
        #
        # Instead we stream each hmmsearch.txt once: write the per-hit CSV as we go, apply
        # the filters inline, and retain only the deduplicated cluster-rep pairs that the
        # single-linkage step below actually consumes. Peak memory is O(surviving pairs).
        # Filter thresholds, comparison operators, the legacy-tblout coverage override and
        # the '-consensus' stripping are all unchanged.
        logging.info("Refining merged superclusters via HMM (streaming)")

        csv_cols = ["target", "query", "seq_E", "seq_score", "tlen", "qlen",
                    "hmm_from", "hmm_to", "ali_from", "ali_to", "hit_format",
                    "hmm_coverage", "seq_coverage", "reciprocal_coverage"]

        def _clip01(x):
            if x < 0.0:
                return 0.0
            return 1.0 if x > 1.0 else x

        def _strip_consensus(name):
            return name[:-10] if name.endswith('-consensus') else name

        # Cluster-rep names are interned to ints so the retained pair set stays compact.
        rep_id = {}

        def _rep(name):
            i = rep_id.get(name)
            if i is None:
                i = len(rep_id)
                rep_id[name] = i
            return i

        pairs = set()
        skipped_lines = 0
        n_rows = 0

        os.makedirs(os.path.dirname(args.output_csv), exist_ok=True)
        with open(args.output_csv, 'w', newline='') as csv_fh:
            writer = csv.writer(csv_fh)
            writer.writerow(csv_cols)
            for sid, mmseqs2_ids in tqdm(supercluster_map.items(), desc="HMM refinement"):
                hmm_txt = os.path.join(args.output_dir, f"hmms/{sid}/hmmsearch.txt")
                if not os.path.exists(hmm_txt):
                    logging.warning(f"Missing {hmm_txt}, skipping")
                    continue

                # Parse HMM search results, handling both new domtblout and legacy tblout formats.
                with open(hmm_txt, 'r') as f:
                    for line in f:
                        if line.startswith('#') or not line.strip():
                            continue
                        row = parse_hmmsearch_hit(line)
                        if row is None:
                            skipped_lines += 1
                            continue
                        n_rows += 1

                        if row["hit_format"] == "tblout":
                            # Legacy hits carry no positional fields; coverage=1.0 preserves
                            # backward compatibility (same as the old legacy_mask override).
                            hmm_cov = 1.0
                            seq_cov = 1.0
                        else:
                            hmm_cov = _clip01((row["hmm_to"] - row["hmm_from"] + 1.0) / row["qlen"]) if row["qlen"] else 0.0
                            seq_cov = _clip01((row["ali_to"] - row["ali_from"] + 1.0) / row["tlen"]) if row["tlen"] else 0.0
                        recip = hmm_cov if hmm_cov < seq_cov else seq_cov

                        writer.writerow([row["target"], row["query"], row["seq_E"], row["seq_score"],
                                         row["tlen"], row["qlen"], row["hmm_from"], row["hmm_to"],
                                         row["ali_from"], row["ali_to"], row["hit_format"],
                                         hmm_cov, seq_cov, recip])

                        # Filter by score, E-value, and reciprocal coverage (lenient by default).
                        if not (row["seq_score"] > MIN_HMM_SEQ_SCORE):
                            continue
                        if not (row["seq_E"] < MAX_HMM_SEQ_EVALUE):
                            continue
                        if not (recip >= MIN_RECIPROCAL_COVERAGE):
                            continue

                        # Remove '-consensus' from the target and query, and drop self hits.
                        t = _strip_consensus(row["target"])
                        q = _strip_consensus(row["query"])
                        if t == q:
                            continue

                        # Deduplicate reversed pairs.
                        a = _rep(t)
                        b = _rep(q)
                        pairs.add((a, b) if a < b else (b, a))

        if skipped_lines:
            logging.warning(f"Skipped {skipped_lines} malformed HMMER output lines.")
        logging.info(f"Parsed {n_rows} HMMER hits; retained {len(pairs)} unique cluster-rep pairs")

        rep_name = [None] * len(rep_id)
        for _name, _i in rep_id.items():
            rep_name[_i] = _name

        # Build adjacency between MMseqs2 cluster reps (not genes)
        adj = defaultdict(set)
        for a, b in pairs:
            na, nb = rep_name[a], rep_name[b]
            adj[na].add(nb)
            adj[nb].add(na)
        del pairs, rep_id, rep_name

        # Single-linkage clustering of MMseqs2 cluster IDs
        seen = set()
        assigned_genes = set()
        final_clusters = []

        for cid in cluster_to_genes.keys():
            if cid in seen:
                continue
            stack = [cid]
            component = set()
            while stack:
                node = stack.pop()
                if node in seen:
                    continue
                seen.add(node)
                component.add(node)
                stack.extend(adj.get(node, []))

            cluster_genes = set()
            for rep in component:
                for gene in cluster_to_genes[rep]:
                    if gene not in assigned_genes:
                        cluster_genes.add(gene)
                        assigned_genes.add(gene)
            final_clusters.append(cluster_genes)

        with open(args.output_clusters, 'w') as out:
            for i, cluster in enumerate(final_clusters):
                for gene in cluster:
                    out.write(f"{i}\t{gene}\n")
    elif args.analysis_type == 'evaluate_deepclust':
        logging.info("Reading MMseqs2 clusters")
        df_clusters = pl.read_csv(args.starting_clusters, separator="\t", has_header=False).rename({"column_1": "cluster", "column_2": "gene"})
        cluster_to_genes = defaultdict(list)
        for row in df_clusters.iter_rows():
            cluster_to_genes[row[0]].append(row[1])

        supercluster_map = defaultdict(list)
        merged_ids = set()
        super_map_file = os.path.join(args.output_dir, 'supercluster_map.csv')
        if not os.path.exists(super_map_file):
            raise FileNotFoundError(f"Missing supercluster map: {super_map_file}")

        with open(super_map_file) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split(',')
                if len(parts) < 2:
                    continue
                sid = parts[0].strip()
                cid = parts[1].strip()
                if not sid or not cid:
                    continue
                supercluster_map[sid].append(cid)
                merged_ids.add(cid)

        # Collect deepclust rows for reporting
        deepclust_rows = []

        final_clusters = []
        assigned_genes = set()

        # Include MMseqs2 clusters never considered for superclustering
        untouched = set(cluster_to_genes.keys()) - merged_ids
        for cid in sorted(untouched):
            genes = set()
            for gene in cluster_to_genes.get(cid, []):
                if gene not in assigned_genes:
                    genes.add(gene)
                    assigned_genes.add(gene)
            if genes:
                final_clusters.append(genes)

        logging.info("Refining merged superclusters via DeepClust")
        results_dir = os.path.join(args.output_dir, "results")
        for sid, mmseqs2_ids in tqdm(supercluster_map.items(), desc="DeepClust refinement"):
            valid_reps = [cid for cid in mmseqs2_ids if cid in cluster_to_genes]
            if not valid_reps:
                continue

            parent = {cid: cid for cid in valid_reps}
            size = {cid: 1 for cid in valid_reps}

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            def union(a, b):
                ra, rb = find(a), find(b)
                if ra == rb:
                    return
                if size[ra] < size[rb]:
                    ra, rb = rb, ra
                parent[rb] = ra
                size[ra] += size[rb]

            deepclust_tsv = os.path.join(results_dir, f"supercluster_{sid}.tsv")
            if os.path.exists(deepclust_tsv):
                with open(deepclust_tsv) as f:
                    for line in f:
                        line = line.strip()
                        if not line or line.startswith('#'):
                            continue
                        parts = line.split('\t')
                        if len(parts) < 2:
                            continue
                        query = parts[0].strip()
                        target = parts[1].strip()
                        if not query or not target:
                            continue
                        deepclust_rows.append({
                            "supercluster": sid,
                            "query": query,
                            "target": target
                        })
                        if query in parent and target in parent:
                            union(query, target)
            else:
                logging.warning(f"Missing {deepclust_tsv}. Reps will remain at MMseqs2 level for supercluster {sid}.")

            components = defaultdict(set)
            for cid in valid_reps:
                components[find(cid)].add(cid)

            for component in components.values():
                component_genes = set()
                for rep in component:
                    for gene in cluster_to_genes.get(rep, []):
                        if gene not in assigned_genes:
                            component_genes.add(gene)
                            assigned_genes.add(gene)
                if component_genes:
                    final_clusters.append(component_genes)

        pd.DataFrame(deepclust_rows, columns=["supercluster", "query", "target"]).to_csv(args.output_csv, index=False)

        with open(args.output_clusters, 'w') as out:
            for i, cluster in enumerate(final_clusters):
                for gene in sorted(cluster):
                    out.write(f"{i}\t{gene}\n")
        
        # # Create a folder called 'top_three_clusters' in the output directory
        # top_three_dir = os.path.join(args.output_dir, 'top_three_clusters')
        # os.makedirs(top_three_dir, exist_ok=True)

        # # Extract the top three clusters based on gene count
        # top_three_clusters = sorted(final_clusters, key=len, reverse=True)[:3]

        # # Extract the genes for the top three clusters and write them to fasta files
        # for i, cluster in enumerate(top_three_clusters):
        #     output_fasta = os.path.join(top_three_dir, f"top_cluster_50_{i+1}.fasta")
        #     extract_fasta_subset(args.proteome, cluster, output_fasta)
        #     logging.info(f"Top cluster {i+1} written to {output_fasta}")






























    # if args.trace_connection:
    #     source, target = args.trace_connection
    #     logging.info(f"Tracing connection path from {source} to {target}")

    #     # Find which cluster source and target belong to
    #     cluster_map = {}
    #     for cluster in refined_super_clusters:
    #         for rep in cluster:
    #             cluster_map[rep] = cluster

    #     if source not in cluster_map or target not in cluster_map:
    #         logging.warning("One or both reps are not in any final cluster.")
    #     elif cluster_map[source] != cluster_map[target]:
    #         logging.warning("Source and target are not in the same cluster.")
    #     else:
    #         # Restrict to only edges between members of the same cluster
    #         valid_nodes = cluster_map[source]
    #         subgraph_adj = defaultdict(set)
    #         for node in valid_nodes:
    #             subgraph_adj[node] = blast_adj[node] & valid_nodes

    #         prev = {source: None}
    #         queue = deque([source])
    #         found = False

    #         while queue:
    #             current = queue.popleft()
    #             if current == target:
    #                 found = True
    #                 break
    #             for neighbor in subgraph_adj[current]:
    #                 if neighbor not in prev:
    #                     prev[neighbor] = current
    #                     queue.append(neighbor)

    #         trace_path_file = f"{args.output_clusters}.trace_path_{source}_to_{target}.txt"
    #         with open(trace_path_file, 'w') as f:
    #             if not found:
    #                 logging.warning(f"No path found between {source} and {target}.")
    #                 f.write(f"No path found between {source} and {target}.\n")
    #             else:
    #                 path = []
    #                 node = target
    #                 while node is not None:
    #                     path.append(node)
    #                     node = prev[node]
    #                 path.reverse()

    #                 f.write(f"Path from {source} to {target}:\n")
    #                 f.write(" → ".join(path) + "\n\n")
    #                 for i in range(len(path) - 1):
    #                     a, b = path[i], path[i+1]
    #                     match = blast_df[((blast_df["query"] == a) & (blast_df["target"] == b)) |
    #                                     ((blast_df["query"] == b) & (blast_df["target"] == a))]
    #                     if match.empty:
    #                         f.write(f"{a} merged with {b} (no BLAST record found)\n")
    #                     else:
    #                         row = match.iloc[0]
    #                         f.write(f"{a} merged with {b} (bitscore={row['bitscore']}, evalue={row['evalue']}, pident={row['pident']})\n")
