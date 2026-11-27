#!/usr/bin/env python3
"""Turn the raw per-genome density table into the curve, with honest error bars.

The one statistical point that matters: THE UNIT OF REPLICATION IS THE TAXON, NOT THE GENOME.
2,460 genomes from 23 taxa are not 2,460 independent trials -- genomes of one family succeed or
fail together, and we have seen the whole range of that (Pantevenvirales 355/355 against
Crassvirales 0/143 at the same density). So:

  * accuracy is computed within each taxon, then averaged ACROSS taxa (the genome-weighted number
    is reported too, as a secondary figure, because it is what a user experiences);
  * confidence intervals come from a CLUSTER BOOTSTRAP that resamples taxa, not genomes. With ten
    taxa those intervals are wide. That is the truth, not a defect of the method;
  * levels are compared PAIRWISE, using the fact that the ladder is nested and every level sees
    the same taxa -- the paired difference has far more power than two independent means.

Two accuracies are reported at every level, and they must not be conflated:
  right neighbourhood   topological, cut-off free -- did the genome land next to its relatives
  correct rank called   depends on the RED cut-offs, which DRIFT as the tree is pruned, because
                        removing deep lineages changes every node's relative depth

The second panel is the one worth having: accuracy against the distance to the nearest relative
that survived. If the replicate curves collapse onto one line there, the finding is that coverage
near the query is what matters, not the size of the reference.

usage: density_aggregate.py results.tsv [--boot 2000] [--out-prefix density]
"""
import argparse, csv, math, random
from collections import defaultdict


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs) if xs else float("nan")


def boot_ci(per_taxon, n_boot, rng, stat=mean):
    """cluster bootstrap: resample TAXA with replacement"""
    if len(per_taxon) < 2:
        return (float("nan"), float("nan"))
    vals = []
    for _ in range(n_boot):
        vals.append(stat(rng.choice(per_taxon) for _ in per_taxon))
    vals.sort()
    return vals[int(0.025 * n_boot)], vals[min(n_boot - 1, int(0.975 * n_boot))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--out-prefix", default="density")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = random.Random(a.seed)

    rows = [r for r in csv.DictReader(open(a.results), delimiter="\t")]
    scored = [r for r in rows if r["right"] != ""]
    skipped = len(rows) - len(scored)

    # ---- per (level, seed, taxon)
    cellt = defaultdict(list)
    for r in scored:
        cellt[(int(r["n_backbone"]), int(r["seed"]), r["taxon"])].append(r)

    per_cell = {}
    for (k, s, taxon), rs in cellt.items():
        per_cell[(k, s, taxon)] = dict(
            right=mean(int(r["right"]) for r in rs),
            new=mean(int(r["called_new"]) for r in rs),
            n=len(rs),
            nearest=sorted(int(r["nearest_relative_nodes"]) for r in rs
                           if r["nearest_relative_nodes"] != "")[len(rs) // 2]
            if any(r["nearest_relative_nodes"] != "" for r in rs) else None,
            fams=mean(int(r["n_families"]) for r in rs),
        )

    levels = sorted({k for k, _, _ in per_cell})
    seeds = sorted({s for _, s, _ in per_cell})
    taxa = sorted({t for _, _, t in per_cell})
    print(f"{len(scored)} genomes scored across {len(levels)} levels x {len(seeds)} replicates "
          f"x {len(taxa)} taxa"
          + (f"  ({skipped} unscored: no surviving relative)" if skipped else ""))

    # ---- the curve
    curve = f"{a.out_prefix}_curve.tsv"
    with open(curve, "w") as fh:
        fh.write("n_backbone\tn_taxa\tn_genomes\tright_taxon_mean\tci_lo\tci_hi\t"
                 "right_genome_weighted\tcalled_new_taxon_mean\tmedian_nearest_relative\t"
                 "mean_families_hit\n")
        print(f"\n{'backbone':>9} {'taxa':>5} {'genomes':>8} {'right (taxon mean)':>22} "
              f"{'right (genomes)':>16} {'nearest rel':>12} {'families':>9}")
        for k in levels:
            cells = [v for (kk, _, _), v in per_cell.items() if kk == k]
            vals = [c["right"] for c in cells]
            lo, hi = boot_ci(vals, a.boot, rng)
            gw = (sum(c["right"] * c["n"] for c in cells) / sum(c["n"] for c in cells))
            nr = sorted(c["nearest"] for c in cells if c["nearest"] is not None)
            nr = nr[len(nr) // 2] if nr else float("nan")
            nf = mean(c["fams"] for c in cells)
            fh.write(f"{k}\t{len({t for (kk,_,t) in per_cell if kk==k})}\t{sum(c['n'] for c in cells)}\t"
                     f"{mean(vals):.4f}\t{lo:.4f}\t{hi:.4f}\t{gw:.4f}\t"
                     f"{mean(c['new'] for c in cells):.4f}\t{nr}\t{nf:.1f}\n")
            print(f"{k:9d} {len({t for (kk,_,t) in per_cell if kk==k}):5d} "
                  f"{sum(c['n'] for c in cells):8d} "
                  f"{mean(vals):8.1%}  [{lo:.1%}, {hi:.1%}] {gw:15.1%} {nr:12} {nf:9.1f}")

    # ---- paired comparisons between neighbouring levels (the ladder is nested, so this is valid)
    print("\npaired level-to-level differences (same taxon, same replicate):")
    pair = f"{a.out_prefix}_paired.tsv"
    with open(pair, "w") as fh:
        fh.write("from\tto\tn_pairs\tmean_diff\tci_lo\tci_hi\tn_improved\tn_worse\n")
        for lo_k, hi_k in zip(levels, levels[1:]):
            d = defaultdict(list)
            for s in seeds:
                for t in taxa:
                    x, y = per_cell.get((lo_k, s, t)), per_cell.get((hi_k, s, t))
                    if x and y:
                        d[t].append(y["right"] - x["right"])
            if not d:
                continue
            per_taxon = [mean(v) for v in d.values()]
            clo, chi = boot_ci(per_taxon, a.boot, rng)
            npair = sum(len(v) for v in d.values())
            imp = sum(1 for v in d.values() for x in v if x > 0)
            wor = sum(1 for v in d.values() for x in v if x < 0)
            fh.write(f"{lo_k}\t{hi_k}\t{npair}\t{mean(per_taxon):.4f}\t{clo:.4f}\t{chi:.4f}\t{imp}\t{wor}\n")
            print(f"  {lo_k:6d} -> {hi_k:6d}:  {mean(per_taxon):+.1%}  [{clo:+.1%}, {chi:+.1%}]  "
                  f"({imp} taxon-replicates better, {wor} worse, of {npair})")

    # ---- second panel: accuracy against how close the nearest surviving relative is
    panel = f"{a.out_prefix}_by_relative.tsv"
    BINS = [(0, 2), (3, 5), (6, 10), (11, 20), (21, 10**9)]
    with open(panel, "w") as fh:
        fh.write("nearest_relative_nodes\tn_taxon_cells\tn_genomes\tright_taxon_mean\tci_lo\tci_hi\n")
        print("\nright neighbourhood vs distance to the nearest surviving relative:")
        for lo_b, hi_b in BINS:
            cells = [v for v in per_cell.values() if v["nearest"] is not None and lo_b <= v["nearest"] <= hi_b]
            if not cells:
                continue
            vals = [c["right"] for c in cells]
            clo, chi = boot_ci(vals, a.boot, rng)
            name = f"{lo_b}-{hi_b}" if hi_b < 10**9 else f"{lo_b}+"
            fh.write(f"{name}\t{len(cells)}\t{sum(c['n'] for c in cells)}\t"
                     f"{mean(vals):.4f}\t{clo:.4f}\t{chi:.4f}\n")
            print(f"  {name:>8} nodes: {mean(vals):6.1%}  [{clo:.1%}, {chi:.1%}]  "
                  f"({len(cells)} taxon-cells, {sum(c['n'] for c in cells)} genomes)")

    # ---- per-taxon detail: which taxa drive the curve
    detail = f"{a.out_prefix}_by_taxon.tsv"
    with open(detail, "w") as fh:
        fh.write("taxon\t" + "\t".join(str(k) for k in levels) + "\n")
        for t in taxa:
            cells = [mean(per_cell[(k, s, t)]["right"] for s in seeds if (k, s, t) in per_cell)
                     if any((k, s, t) in per_cell for s in seeds) else float("nan") for k in levels]
            fh.write(t + "\t" + "\t".join(f"{c:.4f}" for c in cells) + "\n")

    # ---- calibration input: spread vs correctness, pooled over the whole ladder
    calib = f"{a.out_prefix}_spread.tsv"
    EDGES = [0, 1, 2, 3, 10**9]
    with open(calib, "w") as fh:
        fh.write("spread_bin\tn_genomes\tn_taxa\tfrac_right\n")
        print("\nspread vs correctness, pooled over every level (the calibration input):")
        for lo_b, hi_b in zip(EDGES, EDGES[1:]):
            rs = [r for r in scored if r["spread"] not in ("", None) and lo_b <= float(r["spread"]) < hi_b]
            if not rs:
                continue
            name = f"<{hi_b}" if lo_b == 0 else (f"{lo_b}+" if hi_b > 10**8 else f"{lo_b}-{hi_b}")
            fh.write(f"{name}\t{len(rs)}\t{len({r['taxon'] for r in rs})}\t"
                     f"{mean(int(r['right']) for r in rs):.4f}\n")
            print(f"  spread {name:>5}: {mean(int(r['right']) for r in rs):6.1%} right  "
                  f"({len(rs)} genomes from {len({r['taxon'] for r in rs})} taxa)")

    print(f"\nwrote {curve}, {pair}, {panel}, {detail}, {calib}")


if __name__ == "__main__":
    main()
