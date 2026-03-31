#!/usr/bin/env python3
"""
Consolidate gene_tree_lrm.csv files across categories/iterations.

Special handling for category == "other":
- Expand "other" into its constituent EMPATHI subcategories using:
  1) homolog-cluster membership file
  2) per-gene EMPATHI predictions (Annotation field)
  3) EMPATHI category map (other column)
- If one gene tree maps to multiple "other" subcategories, duplicate the row
  once per subcategory.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Consolidate gene_tree_lrm.csv files and expand 'other' into constituent categories."
    )
    p.add_argument("--root", required=True, help="Root directory containing category folders.")
    p.add_argument("--predictions", required=True, help="predictions_empathi.csv path.")
    p.add_argument("--category-map", required=True, help="empathi_categories.csv path.")
    p.add_argument(
        "--other-clusters",
        required=True,
        help="TSV mapping cluster_id <tab> gene_id for the 'other' classification.",
    )
    p.add_argument(
        "--input-filename",
        default="gene_tree_lrm.csv",
        help="Input CSV basename inside each iteration folder (default: gene_tree_lrm.csv).",
    )
    p.add_argument("--output", required=True, help="Output consolidated CSV path.")
    return p


def clean_token(token: str) -> str:
    return token.strip().lower()


def parse_other_subcategories(category_map_csv: Path) -> dict[str, str]:
    canonical: dict[str, str] = {}
    with category_map_csv.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if "other" not in (reader.fieldnames or []):
            raise ValueError(f"'other' column not found in {category_map_csv}")
        for row in reader:
            raw = (row.get("other") or "").strip()
            if not raw:
                continue
            canonical[clean_token(raw)] = raw
    if not canonical:
        raise ValueError(f"No non-empty subcategories found in 'other' column: {category_map_csv}")
    return canonical


def parse_gene_annotations(predictions_csv: Path, other_subcats: dict[str, str]) -> dict[str, set[str]]:
    gene_to_other_categories: dict[str, set[str]] = defaultdict(set)
    other_keys = set(other_subcats.keys())

    with predictions_csv.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if "Annotation" not in fields:
            raise ValueError(f"'Annotation' column not found in {predictions_csv}")

        if "Unnamed: 0" in fields:
            gene_col = "Unnamed: 0"
        elif "gene" in fields:
            gene_col = "gene"
        elif "Gene" in fields:
            gene_col = "Gene"
        else:
            gene_col = fields[0]

        for row in reader:
            gene_id = (row.get(gene_col) or "").strip()
            annotation = (row.get("Annotation") or "").strip()
            if not gene_id or not annotation:
                continue

            tokens = [clean_token(t) for t in annotation.split("|") if t.strip()]
            for t in tokens:
                if t in other_keys:
                    gene_to_other_categories[gene_id].add(other_subcats[t])

    return gene_to_other_categories


def parse_cluster_membership(other_clusters_tsv: Path) -> dict[str, set[str]]:
    cluster_to_genes: dict[str, set[str]] = defaultdict(set)
    with other_clusters_tsv.open("r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if len(row) < 2:
                continue
            cluster_id = row[0].strip()
            gene_id = row[1].strip()
            if not cluster_id or not gene_id:
                continue
            cluster_to_genes[cluster_id].add(gene_id)
    return cluster_to_genes


def build_cluster_to_other_categories(
    cluster_to_genes: dict[str, set[str]],
    gene_to_other_categories: dict[str, set[str]],
) -> dict[str, set[str]]:
    cluster_to_categories: dict[str, set[str]] = {}
    for cluster_id, genes in cluster_to_genes.items():
        cats: set[str] = set()
        for gene in genes:
            cats.update(gene_to_other_categories.get(gene, set()))
        if not cats:
            cats = {"unknown"}
        cluster_to_categories[cluster_id] = cats
    return cluster_to_categories


def extract_cluster_id_from_gene_tree(gene_tree_value: str) -> str | None:
    raw = gene_tree_value.strip()
    if not raw:
        return None

    # Case 1: already a plain tree/cluster numeric ID (e.g., "1000")
    m_plain = re.fullmatch(r"(\d+)", raw)
    if m_plain:
        return m_plain.group(1)

    # Case 2: path-like value with optional decomposition suffix
    tree_path = raw.split("::", 1)[0].strip()
    name = Path(tree_path).name

    # Common explicit filename formats
    for pattern in (
        r"^(\d+)\.contree$",
        r"^(\d+)\.tree$",
        r"^(\d+)\.nwk$",
        r"^(\d+)\.newick$",
        r"^(\d+)\.tree\.pruned$",
    ):
        m = re.match(pattern, name)
        if m:
            return m.group(1)

    # Fallback: trailing numeric token in basename
    m_tail = re.search(r"(\d+)(?:\.[^.]+)?$", name)
    if m_tail:
        return m_tail.group(1)

    return None


def iter_input_csvs(root: Path, input_filename: str) -> list[tuple[str, str, Path]]:
    entries: list[tuple[str, str, Path]] = []
    pattern = f"*/10_species_tree_generation/*/{input_filename}"
    for p in root.glob(pattern):
        # Expected structure: <root>/<category>/10_species_tree_generation/<iteration>/<input_filename>
        try:
            category = p.parent.parent.parent.name
            iteration = p.parent.name
        except Exception:
            continue
        entries.append((category, iteration, p))
    entries.sort(key=lambda x: (x[0], int(x[1]) if x[1].isdigit() else x[1]))
    return entries


def consolidate(
    root: Path,
    input_filename: str,
    output_csv: Path,
    cluster_to_other_categories: dict[str, set[str]],
) -> tuple[int, int, int]:
    inputs = iter_input_csvs(root, input_filename)
    files_processed = 0
    rows_written = 0
    rows_expanded = 0

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8", newline="") as out_f:
        writer = csv.writer(out_f)
        writer.writerow(["gene_tree", "lrm", "num_species", "category", "iteration"])

        for category, iteration, path in inputs:
            files_processed += 1
            with path.open("r", encoding="utf-8", newline="") as in_f:
                reader = csv.DictReader(in_f)
                needed = {"gene_tree", "lrm", "num_species"}
                if not needed.issubset(set(reader.fieldnames or [])):
                    raise ValueError(f"Missing required columns in {path}")

                for row in reader:
                    gene_tree = row["gene_tree"]
                    lrm = row["lrm"]
                    num_species = row["num_species"]

                    if category != "other":
                        writer.writerow([gene_tree, lrm, num_species, category, iteration])
                        rows_written += 1
                        continue

                    cluster_id = extract_cluster_id_from_gene_tree(gene_tree)
                    cats = (
                        sorted(cluster_to_other_categories.get(cluster_id, {"unknown"}))
                        if cluster_id is not None
                        else ["unknown"]
                    )
                    for c in cats:
                        writer.writerow([gene_tree, lrm, num_species, c, iteration])
                        rows_written += 1
                        rows_expanded += 1

    return files_processed, rows_written, rows_expanded


def main() -> int:
    args = build_parser().parse_args()

    root = Path(args.root).resolve()
    predictions = Path(args.predictions).resolve()
    category_map = Path(args.category_map).resolve()
    other_clusters = Path(args.other_clusters).resolve()
    output = Path(args.output).resolve()

    for p in (root, predictions, category_map, other_clusters):
        if not p.exists():
            raise FileNotFoundError(f"Not found: {p}")

    other_subcats = parse_other_subcategories(category_map)
    gene_to_cats = parse_gene_annotations(predictions, other_subcats)
    cluster_to_genes = parse_cluster_membership(other_clusters)
    cluster_to_other_categories = build_cluster_to_other_categories(cluster_to_genes, gene_to_cats)

    files_processed, rows_written, rows_expanded = consolidate(
        root=root,
        input_filename=args.input_filename,
        output_csv=output,
        cluster_to_other_categories=cluster_to_other_categories,
    )

    print(f"output={output}")
    print(f"files_processed={files_processed}")
    print(f"rows_written={rows_written}")
    print(f"rows_expanded_from_other={rows_expanded}")
    print(f"other_clusters={len(cluster_to_other_categories)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
