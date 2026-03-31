#!/usr/bin/env python3
"""
Decompose gene trees with DISCO, prune species tree to matching taxa,
and compute normalized Lin-Rajan-Moret distance for each decomposed tree.

Output CSV columns:
    gene_tree,lrm,num_species
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


def parse_families(families_path: Path) -> list[tuple[str, Path]]:
    families: list[tuple[str, Path]] = []
    family_name: str | None = None

    with families_path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("["):
                continue
            if line.startswith("- "):
                family_name = line[2:].strip()
                continue
            if line.startswith("starting_gene_tree"):
                _, value = line.split("=", 1)
                tree_path = Path(value.strip())
                if not tree_path.is_absolute():
                    tree_path = (families_path.parent / tree_path).resolve()
                families.append((family_name or f"family_{len(families)}", tree_path))

    return families


def load_lrm_module(woodpecker_dir: Path):
    lrm_path = woodpecker_dir / "bin" / "comparing_trees" / "lrm.py"
    if not lrm_path.is_file():
        raise FileNotFoundError(f"Could not find LRM module: {lrm_path}")

    spec = importlib.util.spec_from_file_location("woodpecker_lrm", lrm_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load module from {lrm_path}")

    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)  # type: ignore[attr-defined]
    return module


def leaf_names(node: Any) -> list[str]:
    if node.is_leaf():
        return [node.name] if node.name is not None else []
    out: list[str] = []
    for child in node.children:
        out.extend(leaf_names(child))
    return out


def prune_copy(node: Any, keep_taxa: set[str], node_factory) -> Any | None:
    if node.is_leaf():
        if node.name in keep_taxa:
            return node_factory(name=node.name, children=[])
        return None

    kept_children: list[Any] = []
    for child in node.children:
        pruned = prune_copy(child, keep_taxa, node_factory)
        if pruned is not None:
            kept_children.append(pruned)

    if not kept_children:
        return None
    if len(kept_children) == 1:
        return kept_children[0]
    return node_factory(name=None, children=kept_children)


def run_disco(
    disco_script: Path,
    gene_tree_file: Path,
    output_file: Path,
    delimiter: str,
    min_taxa: int,
) -> None:
    cmd = [
        sys.executable,
        str(disco_script),
        "-i",
        str(gene_tree_file),
        "-o",
        str(output_file),
        "-d",
        delimiter,
        "-m",
        str(min_taxa),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        stderr = (res.stderr or "").strip()
        stdout = (res.stdout or "").strip()
        details = stderr if stderr else stdout
        raise RuntimeError(f"DISCO failed for {gene_tree_file}: {details}")


def read_newick_lines(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def compute_norm_lrm(
    gene_newick: str,
    species_root: Any,
    species_taxa: set[str],
    lrm_module,
) -> tuple[float, int]:
    gene_root = lrm_module.parse_newick(gene_newick)
    gene_leaves = leaf_names(gene_root)
    gene_taxa = set(gene_leaves)

    if len(gene_taxa) != len(gene_leaves):
        raise ValueError("Gene tree has duplicate species labels after DISCO.")
    if len(gene_taxa) < 4:
        raise ValueError("Gene tree has fewer than 4 species; normalized LRM is undefined.")

    missing_from_species = gene_taxa - species_taxa
    if missing_from_species:
        preview = ",".join(sorted(missing_from_species)[:8])
        raise ValueError(f"Gene taxa missing from species tree (showing up to 8): {preview}")

    pruned_species = prune_copy(species_root, gene_taxa, lrm_module.Node)
    if pruned_species is None:
        raise ValueError("Pruned species tree is empty.")

    pruned_taxa = set(leaf_names(pruned_species))
    if pruned_taxa != gene_taxa:
        raise ValueError("Pruned species tree taxa do not match gene tree taxa.")

    _, _, norm_lrm = lrm_module.lrm(gene_root, pruned_species)
    if norm_lrm is None:
        raise ValueError("Normalized LRM is undefined for this tree pair.")

    return float(norm_lrm), len(gene_taxa)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compute normalized LRM between DISCO-decomposed gene trees and pruned species tree."
    )
    parser.add_argument("--families", required=True, help="SpeciesRax families file.")
    parser.add_argument("--species-tree", required=True, help="Reference species tree (Newick).")
    parser.add_argument("--output", required=True, help="Output CSV path.")
    parser.add_argument(
        "--disco-script",
        default="/home/n10461116/git/DISCO/disco.py",
        help="Path to DISCO script (default: /home/n10461116/git/DISCO/disco.py).",
    )
    parser.add_argument(
        "--woodpecker-dir",
        default="/home/n10461116/git/woodpecker",
        help="Path to woodpecker repository (default: /home/n10461116/git/woodpecker).",
    )
    parser.add_argument(
        "--delimiter",
        default="_",
        help="Leaf label delimiter for DISCO species parsing (default: '_').",
    )
    parser.add_argument(
        "--min-taxa",
        type=int,
        default=4,
        help="Minimum taxa cutoff passed to DISCO (-m). Default: 4.",
    )
    parser.add_argument(
        "--limit-families",
        type=int,
        default=0,
        help="Process only first N families (0 = all).",
    )
    parser.add_argument(
        "--temp-dir",
        default="",
        help="Optional temp directory parent. Default uses system temp.",
    )
    parser.add_argument(
        "--keep-temp",
        action="store_true",
        help="Keep temporary DISCO output directory for debugging.",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=25,
        help="Print progress every N families (default: 25).",
    )
    return parser


def main() -> int:
    args = build_arg_parser().parse_args()

    families_path = Path(args.families).resolve()
    species_tree_path = Path(args.species_tree).resolve()
    output_path = Path(args.output).resolve()
    disco_script = Path(args.disco_script).resolve()
    woodpecker_dir = Path(args.woodpecker_dir).resolve()

    if not families_path.is_file():
        raise FileNotFoundError(f"Families file not found: {families_path}")
    if not species_tree_path.is_file():
        raise FileNotFoundError(f"Species tree file not found: {species_tree_path}")
    if not disco_script.is_file():
        raise FileNotFoundError(f"DISCO script not found: {disco_script}")

    lrm_module = load_lrm_module(woodpecker_dir)

    species_newick = species_tree_path.read_text(encoding="utf-8").strip()
    if not species_newick:
        raise ValueError(f"Species tree file is empty: {species_tree_path}")

    species_root = lrm_module.parse_newick(species_newick)
    species_taxa = set(leaf_names(species_root))
    if len(species_taxa) < 4:
        raise ValueError("Species tree has fewer than 4 taxa.")

    families = parse_families(families_path)
    if not families:
        raise ValueError(f"No families parsed from: {families_path}")

    if args.limit_families > 0:
        families = families[: args.limit_families]

    output_path.parent.mkdir(parents=True, exist_ok=True)

    temp_parent = Path(args.temp_dir).resolve() if args.temp_dir else None
    if temp_parent:
        temp_parent.mkdir(parents=True, exist_ok=True)
    temp_dir = Path(tempfile.mkdtemp(prefix="disco_lrm_", dir=str(temp_parent) if temp_parent else None))

    families_processed = 0
    decomposed_seen = 0
    rows_written = 0
    rows_skipped = 0

    try:
        with output_path.open("w", newline="", encoding="utf-8") as out_handle:
            writer = csv.writer(out_handle)
            writer.writerow(["gene_tree", "lrm", "num_species"])

            total = len(families)
            for idx, (family_name, gene_tree_path) in enumerate(families, start=1):
                if idx == 1 or (args.progress_every > 0 and idx % args.progress_every == 0):
                    print(f"[progress] {idx}/{total} families", file=sys.stderr)

                families_processed += 1
                if not gene_tree_path.is_file():
                    print(
                        f"[warn] Missing gene tree file for {family_name}: {gene_tree_path}",
                        file=sys.stderr,
                    )
                    rows_skipped += 1
                    continue

                disco_out = temp_dir / f"{family_name}.disco.nwk"
                try:
                    run_disco(
                        disco_script=disco_script,
                        gene_tree_file=gene_tree_path,
                        output_file=disco_out,
                        delimiter=args.delimiter,
                        min_taxa=args.min_taxa,
                    )
                except Exception as exc:
                    print(f"[warn] {exc}", file=sys.stderr)
                    rows_skipped += 1
                    continue

                decomposed_trees = read_newick_lines(disco_out)
                if not decomposed_trees:
                    print(f"[warn] No DISCO trees produced for {gene_tree_path}", file=sys.stderr)
                    rows_skipped += 1
                    continue

                for decomp_idx, gene_newick in enumerate(decomposed_trees, start=1):
                    decomposed_seen += 1
                    tree_label = f"{gene_tree_path}::decomp_{decomp_idx}"
                    try:
                        norm_lrm, num_species = compute_norm_lrm(
                            gene_newick=gene_newick,
                            species_root=species_root,
                            species_taxa=species_taxa,
                            lrm_module=lrm_module,
                        )
                    except Exception as exc:
                        print(f"[warn] Skipping {tree_label}: {exc}", file=sys.stderr)
                        rows_skipped += 1
                        continue

                    writer.writerow([tree_label, f"{norm_lrm:.6f}", num_species])
                    rows_written += 1

    finally:
        if args.keep_temp:
            print(f"[info] Kept temp dir: {temp_dir}", file=sys.stderr)
        else:
            shutil.rmtree(temp_dir, ignore_errors=True)

    print(
        (
            "[done] "
            f"families_processed={families_processed}, "
            f"decomposed_trees={decomposed_seen}, "
            f"rows_written={rows_written}, "
            f"rows_skipped={rows_skipped}, "
            f"output={output_path}"
        ),
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
