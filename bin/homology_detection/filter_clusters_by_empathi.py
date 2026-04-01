#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import csv
from collections import defaultdict


def normalize_label(text):
    value = text.strip().lower()
    value = value.replace("-", "_")
    value = value.replace(" ", "_")
    value = value.replace("/", "_")
    while "__" in value:
        value = value.replace("__", "_")
    return value.strip("_")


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


def read_categories_map(path):
    term_to_top = defaultdict(set)
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        headers = reader.fieldnames or []
        normalized_headers = [(h, normalize_label(h)) for h in headers if h is not None]
        for _, top_norm in normalized_headers:
            if top_norm:
                term_to_top[top_norm].add(top_norm)

        for row in reader:
            for original_header, top_norm in normalized_headers:
                raw_term = (row.get(original_header) or "").strip()
                if not raw_term:
                    continue
                term_norm = normalize_label(raw_term)
                if not term_norm:
                    continue
                term_to_top[term_norm].add(top_norm)
    return term_to_top


def read_eligible_reps(path):
    eligible = set()
    rows_by_rep = {}
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rep_id = (row.get("rep_id") or "").strip()
            if not rep_id:
                continue
            rows_by_rep[rep_id] = row
            include_value = (row.get("include") or "").strip().lower()
            if include_value in {"true", "1", "yes"}:
                eligible.add(rep_id)
    return eligible, rows_by_rep


def split_annotation(annotation):
    parts = []
    for token in annotation.split("|"):
        token_norm = normalize_label(token)
        if token_norm:
            parts.append(token_norm)
    return parts


def parse_excluded_terms(raw_terms):
    excluded = set()
    for term in raw_terms.split(","):
        term = term.strip()
        if not term:
            continue
        term_norm = normalize_label(term)
        if term_norm:
            excluded.add(term_norm)
        if "/" in term:
            for sub in term.split("/"):
                sub_norm = normalize_label(sub)
                if sub_norm:
                    excluded.add(sub_norm)
    return excluded


def main():
    parser = argparse.ArgumentParser(
        description="Apply EMPATHI-based category exclusions to final homolog clusters."
    )
    parser.add_argument("--source-clusters", required=True, help="Cluster TSV to filter.")
    parser.add_argument("--mmseqs2-clusters", required=True, help="MMseqs2 homolog_cluster.tsv.")
    parser.add_argument("--predictions", required=True, help="EMPATHI predictions_empathi.csv.")
    parser.add_argument("--categories-csv", required=True, help="EMPATHI category mapping CSV.")
    parser.add_argument("--eligible-reps", required=True, help="Eligible reps TSV from prepare step.")
    parser.add_argument("--output-clusters", required=True, help="Filtered clusters output TSV.")
    parser.add_argument("--output-report", required=True, help="Report CSV for excluded representatives.")
    parser.add_argument(
        "--exclude-classifications",
        required=False,
        default="unknown,lysis,defense_systems,transcriptional_regulator,transferase,tail_fibres,tail_appendage",
        help="Comma-separated categories/terms to exclude.",
    )
    args = parser.parse_args()

    source_clusters, source_order = read_cluster_tsv(args.source_clusters)
    mmseqs2_clusters, _ = read_cluster_tsv(args.mmseqs2_clusters)
    eligible_reps, eligible_rows = read_eligible_reps(args.eligible_reps)
    term_to_top = read_categories_map(args.categories_csv)
    excluded_terms = parse_excluded_terms(args.exclude_classifications)

    rep_predictions = {}
    with open(args.predictions, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []
        id_field = None
        for field in fieldnames:
            if field == "Annotation":
                continue
            id_field = field
            break
        if id_field is None and fieldnames:
            id_field = fieldnames[0]

        for row in reader:
            rep_id = ((row.get(id_field) or "").strip() if id_field is not None else "")
            if not rep_id:
                continue
            annotation = (row.get("Annotation") or "").strip()
            rep_predictions[rep_id] = annotation

    excluded_reps = set()
    report_rows = []

    reps_for_reporting = set(eligible_rows.keys()) | set(rep_predictions.keys())
    for rep_id in sorted(reps_for_reporting):
        is_eligible = rep_id in eligible_reps
        annotation = rep_predictions.get(rep_id, "")
        annotation_terms = split_annotation(annotation)

        mapped_top = set()
        matched_terms = set()
        for term in annotation_terms:
            if term in excluded_terms:
                matched_terms.add(term)
            for top in term_to_top.get(term, set()):
                mapped_top.add(top)
                if top in excluded_terms:
                    matched_terms.add(top)

        excluded = is_eligible and len(matched_terms) > 0
        if excluded:
            excluded_reps.add(rep_id)

        report_rows.append(
            {
                "rep_id": rep_id,
                "included_for_empathi": str(is_eligible),
                "excluded_by_empathi": str(excluded),
                "annotation": annotation,
                "matched_exclusion_terms": "|".join(sorted(matched_terms)),
                "mapped_top_categories": "|".join(sorted(mapped_top)),
            }
        )

    genes_to_remove = set()
    for rep_id in excluded_reps:
        for gene_id in mmseqs2_clusters.get(rep_id, []):
            genes_to_remove.add(gene_id)

    filtered_clusters = []
    for cluster_id in source_order:
        kept = [g for g in source_clusters[cluster_id] if g not in genes_to_remove]
        if kept:
            filtered_clusters.append(kept)

    with open(args.output_clusters, "w", encoding="utf-8") as out:
        for i, genes in enumerate(filtered_clusters):
            for gene in genes:
                out.write(f"{i}\t{gene}\n")

    with open(args.output_report, "w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=[
                "rep_id",
                "included_for_empathi",
                "excluded_by_empathi",
                "annotation",
                "matched_exclusion_terms",
                "mapped_top_categories",
            ],
        )
        writer.writeheader()
        writer.writerows(report_rows)

    print(f"source_clusters={len(source_order)}")
    print(f"eligible_reps={len(eligible_reps)}")
    print(f"predicted_reps={len(rep_predictions)}")
    print(f"excluded_reps={len(excluded_reps)}")
    print(f"filtered_clusters={len(filtered_clusters)}")


if __name__ == "__main__":
    main()
