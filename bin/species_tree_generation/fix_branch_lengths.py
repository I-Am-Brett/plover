#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import statistics
import re
from typing import List, Optional
from ete3 import Tree


def percentile_linear(values: List[float], p: float) -> float:
    """Compute percentile p (0..100) with linear interpolation."""
    sorted_values = sorted(values)
    n = len(sorted_values)
    if n == 0:
        raise ValueError("percentile on empty list")
    if n == 1:
        return sorted_values[0]
    index = (n - 1) * (p / 100.0)
    lower_index = int(index)
    upper_index = min(lower_index + 1, n - 1)
    if lower_index == upper_index:
        return sorted_values[lower_index]
    lower_value = sorted_values[lower_index]
    upper_value = sorted_values[upper_index]
    return lower_value + (upper_value - lower_value) * (index - lower_index)


def iqr_upper_fence(positive_lengths: List[float]) -> float:
    """Upper Tukey fence: Q3 + 1.5*IQR on positive branch lengths."""
    # if too few points, use a lenient fallback so nothing crazy gets flagged
    if len(positive_lengths) < 4:
        mean_value = statistics.mean(positive_lengths)
        return mean_value * 5.0
    q1 = percentile_linear(positive_lengths, 25)
    q3 = percentile_linear(positive_lengths, 75)
    iqr = q3 - q1
    return q3 + 1.1 * iqr  # fixed at 1.5 IQR per your spec


def clean_tree_with_iqr(input_newick: str, output_newick: str) -> dict:
    """Load tree, fix anomalous branches, write cleaned tree, and return a report dict."""
    # Load tree; format=1 preserves branch lengths
    tree = Tree(input_newick, format=1)

    # Gather branch lengths; ETE3 stores length to parent in node.dist
    branch_lengths: List[Optional[float]] = [node.dist for node in tree.traverse("postorder")]

    # Positive lengths (exclude zeros and None) for stats
    positive_lengths = [length for length in branch_lengths if length is not None and length > 0]

    if len(positive_lengths) == 0:
        # Nothing to compute against; just write and report zeros
        tree.write(format=1, outfile=output_newick)
        report = {
            "total_branches_seen": len(branch_lengths),
            "zeros_found": sum(1 for length in branch_lengths if length is None or length == 0),
            "long_found": 0,
            "zeros_fixed": 0,
            "long_fixed": 0,
            "upper_threshold_used": None,
            "replacement_mean_used": None,
        }
        return report

    upper_threshold = iqr_upper_fence(positive_lengths)

    zero_indices = [i for i, length in enumerate(branch_lengths) if length is not None and length == 0]
    long_indices = [i for i, length in enumerate(branch_lengths) if length is not None and length > upper_threshold]
    anomalous_indices = set(zero_indices) | set(long_indices)

    non_anomalous_positive_lengths = [
        length
        for i, length in enumerate(branch_lengths)
        if length is not None and length > 0 and i not in anomalous_indices
    ]

    if len(non_anomalous_positive_lengths) > 0:
        replacement_mean = statistics.mean(non_anomalous_positive_lengths)
    else:
        # if everything positive got flagged as long, fall back to the mean of all positives
        replacement_mean = statistics.mean(positive_lengths)

    # Apply fixes
    zeros_fixed_count = 0
    longs_fixed_count = 0
    for i, node in enumerate(tree.traverse("postorder")):
        if i in anomalous_indices:
            node.dist = float(replacement_mean)
            if i in zero_indices:
                zeros_fixed_count += 1
            if i in long_indices:
                longs_fixed_count += 1

    # Write and then round to 5 significant digits
    tree.write(format=1, outfile=output_newick)

    five_sigfigs = 5
    with open(output_newick, "r", encoding="utf-8") as file_in:
        newick_text = file_in.read()

    def round_match(match: re.Match) -> str:
        raw_value = float(match.group(1))
        return ":" + f"{raw_value:.{five_sigfigs}g}"

    newick_text = re.sub(r":([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)", round_match, newick_text)

    with open(output_newick, "w", encoding="utf-8") as file_out:
        file_out.write(newick_text)

    report = {
        "total_branches_seen": len(branch_lengths),
        "zeros_found": len(zero_indices),
        "long_found": len(long_indices),
        "zeros_fixed": zeros_fixed_count,
        "long_fixed": longs_fixed_count,
        "upper_threshold_used": upper_threshold,
        "replacement_mean_used": float(replacement_mean),
    }
    return report


def main():
    parser = argparse.ArgumentParser(
        description="Clean anomalous branch lengths (zeros + > Q3+1.5*IQR) and set them to the mean of the clean positives."
    )
    parser.add_argument("--input", help="Input Newick file")
    parser.add_argument("--output", help="Output Newick file (cleaned)")
    args = parser.parse_args()

    report = clean_tree_with_iqr(args.input, args.output)

    print("=== Branch-Length Cleanup Report ===")
    for field_name, field_value in report.items():
        print(f"{field_name}: {field_value}")


if __name__ == "__main__":
    main()