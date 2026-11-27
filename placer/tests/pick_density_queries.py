#!/usr/bin/env python3
"""Choose the query taxa for the density curve and split them into disjoint batches.

Why batches. If every query taxon is removed at once, the top of the ladder is not the full
backbone -- 23 taxa is 2,460 of 6,446 genomes, so "100% density" would really be 62%. Query taxa
are therefore split into batches small enough that removing one is a rounding error, and each
batch gets its own build at each level. Within a batch the taxa must be disjoint AND not each
other's close relatives, or they would hide each other's sisters.

Selection. Taxa are eligible if they are monophyletic enough to score and have enough genomes to
give a per-taxon rate, and are then picked to SPAN the thing that actually drives accuracy: how
many close relatives the taxon has. Pantevenvirales scored 355/355 and Crassvirales 0/143 at the
same backbone density, so a query set that is all well-connected taxa will produce a flat and
useless curve. Taxa are binned by sister-clade size and sampled across the bins.

usage: pick_density_queries.py --n-taxa 10 --batches 3 --out tests/density/queries
       (writes queries/batch_<i>.txt and queries/manifest.tsv)
"""
import argparse, csv, os, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "placer"))
import config, lvl2_common as L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=config.DATA)
    ap.add_argument("--ranks", default="Family,Genus")
    ap.add_argument("--min-genomes", type=int, default=10)
    ap.add_argument("--max-genomes", type=int, default=200)
    ap.add_argument("--target-genomes", type=int, default=60,
                    help="preferred taxon size: big enough for a per-taxon rate, small enough to batch")
    ap.add_argument("--max-fragments", type=int, default=4, help="skip taxa scattered over more places")
    ap.add_argument("--n-taxa", type=int, default=10)
    ap.add_argument("--batches", type=int, default=3)
    ap.add_argument("--max-batch-frac", type=float, default=0.05,
                    help="a batch may not remove more than this fraction of the backbone")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    t = L.parse_tree(open(os.path.join(a.data, "species_tree", "output_rooted.treefile")).read().strip())
    tips = [set() for _ in t["ch"]]
    for v in L.postorder(t):
        tips[v] = {t["lab"][v]} if not t["ch"][v] else set().union(*(tips[c] for c in t["ch"][v]))
    backbone = tips[t["root"]]
    tax = [r for r in csv.DictReader(open(os.path.join(a.data, "tables", "taxonomy.tsv")), delimiter="\t")
           if r["Accession"] in backbone]

    def profile(held):
        """fragments of the taxon on the backbone, and the union of their sister clades"""
        blocks, stack = [], [t["root"]]
        while stack:
            v = stack.pop()
            if tips[v] and tips[v] <= held:
                blocks.append(v)
            else:
                stack.extend(t["ch"][v])
        sisters, mrcas = set(), []
        for b in blocks:
            u, sis = b, set()
            while t["par"][u] >= 0 and not sis:
                sis = tips[t["par"][u]] - tips[u] - held
                u = t["par"][u]
            if sis:
                sisters |= sis
                mrcas.append(u)
        return blocks, sisters, mrcas

    cand = []
    for rank in a.ranks.split(","):
        groups = defaultdict(set)
        for r in tax:
            name = r[rank]
            if name and name != "Unclassified":
                groups[name].add(r["Accession"])
        for name, held in groups.items():
            if not (a.min_genomes <= len(held) <= a.max_genomes):
                continue
            blocks, sisters, mrcas = profile(held)
            if not sisters or len(blocks) > a.max_fragments:
                continue
            cand.append(dict(rank=rank, taxon=name, n=len(held), fragments=len(blocks),
                             n_sisters=len(sisters), genomes=held, sisters=sisters))
    if not cand:
        raise SystemExit("no eligible taxa -- relax --min-genomes / --max-fragments")
    print(f"{len(cand)} eligible taxa")

    # ---- span the connectedness axis: bin by sister-clade size, take from each bin in turn
    cand.sort(key=lambda c: c["n_sisters"])
    nb = min(a.n_taxa, len(cand))
    picked, used = [], set()
    for i in range(nb):
        lo = (i * len(cand)) // nb
        hi = max(lo + 1, ((i + 1) * len(cand)) // nb)
        bin_ = [c for c in cand[lo:hi] if c["taxon"] not in used]
        if not bin_:
            continue
        # inside a bin take the taxon nearest the target size: large enough for a stable
        # per-taxon rate, small enough that several fit in one batch under the cap
        c = min(bin_, key=lambda c: abs(c["n"] - a.target_genomes))
        picked.append(c); used.add(c["taxon"])

    # ---- batch: disjoint genomes, no taxon sharing another's sisters, under the size cap
    cap = int(a.max_batch_frac * len(backbone))
    batches = [[] for _ in range(a.batches)]
    for c in sorted(picked, key=lambda c: -c["n"]):
        for b in sorted(batches, key=lambda b: sum(x["n"] for x in b)):
            if sum(x["n"] for x in b) + c["n"] > cap:
                continue
            if any(x["genomes"] & c["genomes"] or x["genomes"] & c["sisters"]
                   or x["sisters"] & c["genomes"] for x in b):
                continue                                   # would hide each other's relatives
            b.append(c); break
        else:
            print(f"  ! {c['rank']} {c['taxon']} ({c['n']} genomes) did not fit any batch -- dropped")
    batches = [b for b in batches if b]

    os.makedirs(a.out, exist_ok=True)
    with open(f"{a.out}/manifest.tsv", "w") as mf:
        mf.write("batch\trank\ttaxon\tn_genomes\tfragments\tn_sister_genomes\n")
        for i, b in enumerate(batches, 1):
            with open(f"{a.out}/batch_{i}.txt", "w") as fh:
                for c in b:
                    fh.write(f"# {c['rank']}\t{c['taxon']}\n")
                    fh.writelines(f"{g}\n" for g in sorted(c["genomes"]))
                    mf.write(f"{i}\t{c['rank']}\t{c['taxon']}\t{c['n']}\t{c['fragments']}\t{c['n_sisters']}\n")
            tot = sum(c["n"] for c in b)
            print(f"  batch {i}: {len(b)} taxa, {tot} genomes ({tot/len(backbone):.1%} of backbone) -- "
                  + ", ".join(f"{c['taxon']}({c['n']})" for c in b))
    print(f"wrote {a.out}/batch_*.txt and {a.out}/manifest.tsv")


if __name__ == "__main__":
    main()
