#!/usr/bin/env python3
"""Split the placer's work into a fixed number of balanced chunks.

Follows Plover's own chunking (bin/misc/make_chunks.py): always writes exactly --max-chunks files,
padded with empty ones, so the Snakemake DAG is static and no checkpoint is needed. Work is dealt
out biggest-first onto the least-loaded chunk (longest-processing-time), using a cost per item:

  genomes  : one line per genome FASTA; cost = file size
  families : one line per "family<TAB>first_query<TAB>n_queries"; cost = queries x reference size
             (queries x n_ref x n_cols), which is what predicts EPA-ng's run time. A family whose
             cost exceeds --split-above times the average chunk cost is cut into several query
             ranges so one giant family cannot set the wall-clock on its own.

usage:
  chunking.py genomes  --input genome_list.txt --output chunks_dir --max-chunks 100
  chunking.py families --input assignments.tsv --output chunks_dir --max-chunks 100 [--split-above 0.5]
"""
import argparse, csv, heapq, json, os, sys
from collections import Counter

try:
    from . import config
except ImportError:
    import config


def deal(items, max_chunks):
    """items: (cost, payload). Biggest first onto the least-loaded chunk."""
    chunks = [[] for _ in range(max_chunks)]
    heap = [(0, i) for i in range(max_chunks)]
    heapq.heapify(heap)
    for cost, payload in sorted(items, key=lambda x: -x[0]):
        load, i = heapq.heappop(heap)
        chunks[i].append(payload)
        heapq.heappush(heap, (load + cost, i))
    return chunks


def write(chunks, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    for i, lines in enumerate(chunks):
        tmp = f"{out_dir}/chunk_{i}.txt.tmp"
        with open(tmp, "w") as fh:
            fh.write("".join(l + "\n" for l in lines))
        os.replace(tmp, f"{out_dir}/chunk_{i}.txt")
    used = sum(1 for c in chunks if c)
    print(f"wrote {len(chunks)} chunks to {out_dir} ({used} with work, {len(chunks) - used} empty)")


def family_cost(fam, n_queries, sizes):
    n_ref, n_cols = sizes.get(fam, (100, 100))
    return n_queries * n_ref * n_cols


def ref_sizes():
    """reference size per family, from the shipped reference sets"""
    out = {}
    for fam in os.listdir(config.REFS):
        meta = os.path.join(config.REFS, fam, "meta.json")
        if os.path.exists(meta):
            m = json.load(open(meta))
            out[fam] = (m["n_ref"], m["n_cols"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("type", choices=["genomes", "families"])
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--max-chunks", type=int, default=100)
    ap.add_argument("--split-above", type=float, default=0.5,
                    help="split a family whose cost exceeds this fraction of the average chunk cost")
    a = ap.parse_args()

    if a.type == "genomes":
        paths = [l.strip() for l in open(a.input) if l.strip()]
        items = [(os.path.getsize(p) if os.path.exists(p) else 1, p) for p in paths]
        write(deal(items, a.max_chunks), a.output)
        return

    counts = Counter()
    for r in csv.DictReader(open(a.input), delimiter="\t"):
        counts[r["family"]] += 1
    if not counts:
        write([[] for _ in range(a.max_chunks)], a.output)
        return
    sizes = ref_sizes()
    total = sum(family_cost(f, n, sizes) for f, n in counts.items())
    limit = a.split_above * total / a.max_chunks        # cost above which a family is split
    items, n_split = [], 0
    for fam, n in counts.items():
        cost = family_cost(fam, n, sizes)
        if cost > limit > 0:
            parts = min(n, int(cost / limit) + 1)       # never more parts than queries
            step = -(-n // parts)
            n_split += 1
            for start in range(0, n, step):
                take = min(step, n - start)
                items.append((family_cost(fam, take, sizes), f"{fam}\t{start}\t{take}"))
        else:
            items.append((cost, f"{fam}\t0\t{n}"))
    write(deal(items, a.max_chunks), a.output)
    print(f"{len(counts)} families, {sum(counts.values())} queries; {n_split} large families split into query ranges")


if __name__ == "__main__":
    main()
