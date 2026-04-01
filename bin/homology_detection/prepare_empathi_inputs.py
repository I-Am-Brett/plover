#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import csv
from collections import defaultdict


def read_cluster_tsv(path):
    cluster_to_genes = defaultdict(list)
    cluster_order = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            cluster_id = parts[0].strip()
            gene_id = parts[1].strip()
            if not cluster_id or not gene_id:
                continue
            if cluster_id not in cluster_to_genes:
                cluster_order.append(cluster_id)
            cluster_to_genes[cluster_id].append(gene_id)
    return cluster_to_genes, cluster_order


def read_fasta(path):
    seqs = {}
    order = []
    current = None
    seq_chunks = []
    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    seqs[current] = "".join(seq_chunks)
                current = line[1:].split()[0]
                seq_chunks = []
                order.append(current)
            else:
                seq_chunks.append(line)
    if current is not None:
        seqs[current] = "".join(seq_chunks)
    return seqs, order


def write_wrapped_fasta(path, rep_order, rep_seqs, include_set, width=80):
    written = 0
    with open(path, "w", encoding="utf-8") as out:
        for rep_id in rep_order:
            if rep_id not in include_set:
                continue
            seq = rep_seqs.get(rep_id)
            if not seq:
                continue
            out.write(f">{rep_id}\n")
            for i in range(0, len(seq), width):
                out.write(seq[i:i + width] + "\n")
            written += 1
    return written


def unique_items(items):
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def main():
    parser = argparse.ArgumentParser(
        description="Prepare EMPATHI input FASTA by filtering MMseqs2 representative sequences."
    )
    parser.add_argument("--mode", required=True, choices=["fast", "full"], help="Plover homology mode.")
    parser.add_argument("--rep-fasta", required=True, help="MMseqs2 representative FASTA.")
    parser.add_argument("--mmseqs2-clusters", required=True, help="MMseqs2 homolog_cluster.tsv.")
    parser.add_argument("--source-clusters", required=True, help="Clusters used for size filtering basis.")
    parser.add_argument("--output-fasta", required=True, help="Filtered representative FASTA for EMPATHI.")
    parser.add_argument("--output-eligible", required=True, help="TSV summary of kept/skipped reps.")
    parser.add_argument(
        "--max-cluster-size-to-exclude",
        required=False,
        type=int,
        default=3,
        help="Exclude reps when their size basis is <= this threshold.",
    )
    args = parser.parse_args()

    mmseqs2_clusters, _ = read_cluster_tsv(args.mmseqs2_clusters)
    source_clusters, source_order = read_cluster_tsv(args.source_clusters)
    rep_seqs, rep_order = read_fasta(args.rep_fasta)

    final_cluster_sizes = {}
    gene_to_final_cluster = {}
    if args.mode == "full":
        for cluster_id in source_order:
            genes = unique_items(source_clusters[cluster_id])
            final_cluster_sizes[cluster_id] = len(genes)
            for gene in genes:
                gene_to_final_cluster[gene] = cluster_id

    include_set = set()
    rows = []
    for rep_id in sorted(mmseqs2_clusters.keys()):
        genes = unique_items(mmseqs2_clusters.get(rep_id, []))
        mmseqs2_size = len(genes)
        reason = ""

        if args.mode == "fast":
            basis_size = mmseqs2_size
            basis_type = "mmseqs2_cluster_size"
            source_cluster_ids = [rep_id]
        else:
            mapped_final_clusters = sorted(
                {gene_to_final_cluster[g] for g in genes if g in gene_to_final_cluster}
            )
            source_cluster_ids = mapped_final_clusters
            if mapped_final_clusters:
                basis_size = max(final_cluster_sizes[c] for c in mapped_final_clusters)
                basis_type = "final_cluster_size"
            else:
                basis_size = 0
                basis_type = "final_cluster_size_missing"
                reason = "missing_final_cluster_assignment"

        include = basis_size > args.max_cluster_size_to_exclude
        if include and rep_id not in rep_seqs:
            include = False
            reason = "missing_rep_sequence"
        elif not include and not reason:
            reason = f"size_le_{args.max_cluster_size_to_exclude}"

        if include:
            include_set.add(rep_id)

        rows.append(
            {
                "rep_id": rep_id,
                "include": str(include),
                "mmseqs2_cluster_size": mmseqs2_size,
                "basis_size": basis_size,
                "basis_type": basis_type,
                "source_cluster_ids": ";".join(source_cluster_ids),
                "reason": reason,
            }
        )

    written = write_wrapped_fasta(args.output_fasta, rep_order, rep_seqs, include_set)

    with open(args.output_eligible, "w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(
            out,
            delimiter="\t",
            fieldnames=[
                "rep_id",
                "include",
                "mmseqs2_cluster_size",
                "basis_size",
                "basis_type",
                "source_cluster_ids",
                "reason",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"mode={args.mode}")
    print(f"total_reps={len(rows)}")
    print(f"included_reps={len(include_set)}")
    print(f"written_reps={written}")


if __name__ == "__main__":
    main()
