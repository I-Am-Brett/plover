#!/usr/bin/env python3
"""
Category-level statistical testing for LRM values.

Outputs:
1) Category summary table
2) Global Kruskal-Wallis table
3) Full pairwise Dunn test table with multiple-testing correction
"""

from __future__ import annotations

import argparse
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run LRM category statistics.")
    p.add_argument("--input", required=True, help="Consolidated CSV with columns: lrm, category")
    p.add_argument("--output-dir", required=True, help="Directory for result CSVs")
    p.add_argument("--permutations", type=int, default=5000, help="Permutation count for global Kruskal p-value")
    p.add_argument("--seed", type=int, default=42, help="Random seed for permutations")
    return p.parse_args()


def norm_sf(z: float) -> float:
    """Survival function for standard normal."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def tie_correction(values: np.ndarray) -> float:
    n = len(values)
    if n < 2:
        return 1.0
    counts = pd.Series(values).value_counts(dropna=False).to_numpy(dtype=float)
    tie_sum = np.sum(counts**3 - counts)
    denom = (n**3 - n)
    if denom <= 0:
        return 1.0
    return float(1.0 - (tie_sum / denom))


def p_adjust_holm(pvals: np.ndarray) -> np.ndarray:
    m = len(pvals)
    order = np.argsort(pvals)
    adjusted = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        factor = m - rank
        val = factor * pvals[idx]
        running_max = max(running_max, val)
        adjusted[idx] = min(1.0, running_max)
    return adjusted


def p_adjust_bh(pvals: np.ndarray) -> np.ndarray:
    m = len(pvals)
    order = np.argsort(pvals)
    adjusted = np.empty(m, dtype=float)
    running_min = 1.0
    for rev_rank, idx in enumerate(order[::-1], start=1):
        rank = m - rev_rank + 1
        val = pvals[idx] * m / rank
        running_min = min(running_min, val)
        adjusted[idx] = min(1.0, running_min)
    return adjusted


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    """Efficient Cliff's delta via Mann-Whitney U from average ranks."""
    n1 = len(x)
    n2 = len(y)
    if n1 == 0 or n2 == 0:
        return float("nan")
    pooled = np.concatenate([x, y])
    ranks = pd.Series(pooled).rank(method="average").to_numpy(dtype=float)
    r1 = np.sum(ranks[:n1])
    u1 = r1 - (n1 * (n1 + 1) / 2.0)
    return float((2.0 * u1) / (n1 * n2) - 1.0)


def kruskal_wallis_from_ranks(
    rank_sums: np.ndarray,
    group_sizes: np.ndarray,
    n_total: int,
    tie_corr: float,
) -> tuple[float, float]:
    h_raw = (12.0 / (n_total * (n_total + 1.0))) * np.sum((rank_sums**2) / group_sizes) - 3.0 * (n_total + 1.0)
    h_corr = h_raw / tie_corr if tie_corr > 0 else float("nan")
    return float(h_raw), float(h_corr)


def chi_square_sf_wilson_hilferty(x: float, df: int) -> float:
    """
    Approximate chi-square survival function using Wilson-Hilferty transform.
    Good enough for reporting alongside permutation p-value.
    """
    if df <= 0 or x < 0:
        return float("nan")
    if x == 0:
        return 1.0
    z = ((x / df) ** (1.0 / 3.0) - (1.0 - 2.0 / (9.0 * df))) / math.sqrt(2.0 / (9.0 * df))
    return norm_sf(z)


def main() -> int:
    args = parse_args()
    input_csv = Path(args.input).resolve()
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_csv)
    if "lrm" not in df.columns or "category" not in df.columns:
        raise ValueError("Input CSV must contain columns: lrm, category")

    df["lrm"] = pd.to_numeric(df["lrm"], errors="coerce")
    df["category"] = df["category"].astype(str)
    df = df.dropna(subset=["lrm", "category"]).copy()

    # Summary table
    summary = (
        df.groupby("category", dropna=False)["lrm"]
        .agg(
            n="size",
            mean="mean",
            median="median",
            std="std",
            min="min",
            q1=lambda s: s.quantile(0.25),
            q3=lambda s: s.quantile(0.75),
            max="max",
            zeros=lambda s: int((s == 0).sum()),
            ones=lambda s: int((s == 1).sum()),
        )
        .reset_index()
    )
    summary["zero_frac"] = summary["zeros"] / summary["n"]
    summary["one_frac"] = summary["ones"] / summary["n"]
    summary = summary.sort_values("n", ascending=False).reset_index(drop=True)
    summary.to_csv(out_dir / "lrm_category_summary.csv", index=False)

    # Full-data ranks for Kruskal + Dunn
    df["rank_full"] = df["lrm"].rank(method="average")
    n_total = len(df)
    categories = sorted(df["category"].unique().tolist())
    k = len(categories)
    cat_to_idx = {c: i for i, c in enumerate(categories)}

    grouped = df.groupby("category", sort=True)
    n_i = grouped.size().reindex(categories).to_numpy(dtype=float)
    rank_sums = grouped["rank_full"].sum().reindex(categories).to_numpy(dtype=float)
    rank_means = rank_sums / n_i

    tie_corr = tie_correction(df["lrm"].to_numpy())
    h_raw, h_corr = kruskal_wallis_from_ranks(rank_sums, n_i, n_total, tie_corr)
    df_chi = k - 1
    p_chi_approx = chi_square_sf_wilson_hilferty(h_corr, df_chi)

    # Permutation p-value for global H
    rng = np.random.default_rng(args.seed)
    ranks = df["rank_full"].to_numpy(dtype=float)
    group_sizes = n_i.astype(int)
    cuts = np.cumsum(group_sizes)[:-1]
    ge_count = 0
    for _ in range(args.permutations):
        perm = rng.permutation(ranks)
        chunks = np.split(perm, cuts)
        perm_rank_sums = np.array([chunk.sum() for chunk in chunks], dtype=float)
        _, h_perm = kruskal_wallis_from_ranks(perm_rank_sums, n_i, n_total, tie_corr)
        if h_perm >= h_corr:
            ge_count += 1
    p_perm = (ge_count + 1.0) / (args.permutations + 1.0)

    eps_sq = float((h_corr - k + 1.0) / (n_total - k)) if n_total > k else float("nan")

    global_df = pd.DataFrame(
        [
            {
                "test": "Kruskal-Wallis",
                "n_total": n_total,
                "k_categories": k,
                "df": df_chi,
                "H_raw": h_raw,
                "H_tie_corrected": h_corr,
                "tie_correction": tie_corr,
                "epsilon_squared": eps_sq,
                "p_chi_square_approx": p_chi_approx,
                "permutations": args.permutations,
                "p_permutation": p_perm,
            }
        ]
    )
    global_df.to_csv(out_dir / "lrm_global_kruskal.csv", index=False)

    # Pairwise Dunn tests (full table)
    cat_values = {c: grouped.get_group(c)["lrm"].to_numpy(dtype=float) for c in categories}
    cat_median = {c: float(np.median(cat_values[c])) for c in categories}

    pair_rows = []
    for c1, c2 in combinations(categories, 2):
        i = cat_to_idx[c1]
        j = cat_to_idx[c2]
        n1 = int(n_i[i])
        n2 = int(n_i[j])

        denom = math.sqrt((tie_corr * n_total * (n_total + 1.0) / 12.0) * ((1.0 / n1) + (1.0 / n2)))
        z = (rank_means[i] - rank_means[j]) / denom if denom > 0 else float("nan")
        p_two = 2.0 * norm_sf(abs(z)) if math.isfinite(z) else float("nan")
        p_one_c1_gt_c2 = norm_sf(z) if math.isfinite(z) else float("nan")
        p_one_c2_gt_c1 = norm_sf(-z) if math.isfinite(z) else float("nan")

        med1 = cat_median[c1]
        med2 = cat_median[c2]
        delta = cliffs_delta(cat_values[c1], cat_values[c2])

        pair_rows.append(
            {
                "category_1": c1,
                "category_2": c2,
                "n_1": n1,
                "n_2": n2,
                "median_1": med1,
                "median_2": med2,
                "median_diff_1_minus_2": med1 - med2,
                "rank_mean_1": rank_means[i],
                "rank_mean_2": rank_means[j],
                "z_dunn": z,
                "p_two_sided": p_two,
                "p_one_sided_1_gt_2": p_one_c1_gt_c2,
                "p_one_sided_2_gt_1": p_one_c2_gt_c1,
                "cliffs_delta_1_vs_2": delta,
                "low_n_flag": (n1 < 5) or (n2 < 5),
                "direction_by_median": (
                    "1>worse" if med1 > med2 else ("2>worse" if med2 > med1 else "tie")
                ),
            }
        )

    pair_df = pd.DataFrame(pair_rows)
    if not pair_df.empty:
        p_two = pair_df["p_two_sided"].to_numpy(dtype=float)
        p_one = pair_df["p_one_sided_1_gt_2"].to_numpy(dtype=float)
        pair_df["p_two_sided_holm"] = p_adjust_holm(p_two)
        pair_df["p_two_sided_bh"] = p_adjust_bh(p_two)
        pair_df["p_one_sided_1_gt_2_holm"] = p_adjust_holm(p_one)
        pair_df["p_one_sided_1_gt_2_bh"] = p_adjust_bh(p_one)
        pair_df["sig_two_sided_holm_0.05"] = pair_df["p_two_sided_holm"] < 0.05
        pair_df["sig_1_gt_2_holm_0.05"] = pair_df["p_one_sided_1_gt_2_holm"] < 0.05

    pair_df = pair_df.sort_values(["p_two_sided_holm", "p_two_sided", "category_1", "category_2"]).reset_index(drop=True)
    pair_df.to_csv(out_dir / "lrm_pairwise_dunn_full.csv", index=False)

    print(f"input={input_csv}")
    print(f"output_dir={out_dir}")
    print(f"n_rows={n_total}")
    print(f"n_categories={k}")
    print(f"global_H={h_corr:.6f}")
    print(f"global_p_perm={p_perm:.6g}")
    print(f"pairwise_rows={len(pair_df)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

