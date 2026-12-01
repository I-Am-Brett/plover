#!/usr/bin/env python3
"""Score one density-curve cell and append one row PER GENOME to a raw results table.

Nothing is aggregated here on purpose. The raw table is the input to both analyses:
density_aggregate.py builds the curve from it, and the confidence calibration is fitted on the
same `spread` and `right` columns, so the two sections of the chapter cannot disagree.

Scoring is topological, for the reason recorded in score_holdout.py: branch-length distance is
unusable on this tree (root-to-tip spans 2.4-13.1), so a placement sitting inside the correct
clade can be "further" from its own relatives than from an unrelated genome nearby.

One thing differs from score_holdout.py, and it matters at low density. A holdout keeps the whole
rest of the backbone, so the taxon's true sister clade always survives. Here most of the backbone
is gone and the sister clade may be gone with it. Climbing stops at the first ancestor whose
non-query descendants include a RETAINED genome, so the target is always "the nearest relatives
that still exist" -- which is the only question a sparse reference can be asked.

usage: score_density.py <cell_data_dir> <run_out_dir> <batch_queries.txt> <results.tsv> [--full DATA]
"""
import csv, json, os, sys
from collections import deque

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "placer"))

data, out, qfile, results = sys.argv[1:5]
FULL = os.environ.get("PLACER_FULL_DATA", os.path.join(os.path.dirname(HERE), "data"))
os.environ["PLACER_DATA"] = data
import config, lvl2_common as L

ADJACENT, NEAR = 3, 10
cell = json.load(open(f"{data}/density.json"))
retained = set(cell["retained"])
queries = set(cell["queries"])

# ---- genome -> (rank, taxon), from the batch file's comment headers
members, rank_of, cur = {}, {}, None
for line in open(qfile):
    line = line.rstrip("\n")
    if line.startswith("#"):
        r, name = line.lstrip("# ").split("\t")
        cur = name; rank_of[name] = r; members[name] = set()
    elif line.strip():
        members[cur].add(line.split()[0])

# ---- full backbone: fragments and the nearest relatives that survived the subsample
ft = L.parse_tree(open(f"{FULL}/species_tree/output_rooted.treefile").read().strip())
tips = [set() for _ in ft["ch"]]
for v in L.postorder(ft):
    tips[v] = {ft["lab"][v]} if not ft["ch"][v] else set().union(*(tips[c] for c in ft["ch"][v]))


def fragments_and_sisters(held):
    blocks, stack = [], [ft["root"]]
    while stack:
        v = stack.pop()
        if tips[v] and tips[v] <= held:
            blocks.append(v)
        else:
            stack.extend(ft["ch"][v])
    sisters = []
    for b in blocks:
        u, sis = b, set()
        while ft["par"][u] >= 0 and not sis:
            # a sister set only counts once it holds a genome that is still in this backbone
            cand = tips[ft["par"][u]] - tips[u] - held
            sis = cand & retained
            u = ft["par"][u]
        if sis:
            sisters.append(sis)
    return blocks, sisters


# ---- distance from every query genome to the nearest retained genome, on the FULL tree.
# Multi-source BFS over the tree as an undirected graph: O(n), not |queries| x |retained|.
adj = [[] for _ in ft["ch"]]
for v in range(len(ft["ch"])):
    for c in ft["ch"][v]:
        adj[v].append(c); adj[c].append(v)
leaf_full = {ft["lab"][v]: v for v in range(len(ft["ch"])) if not ft["ch"][v] and ft["lab"][v]}
dist = [-1] * len(ft["ch"])
dq = deque()
for g in retained:
    if g in leaf_full:
        dist[leaf_full[g]] = 0; dq.append(leaf_full[g])
while dq:
    v = dq.popleft()
    for w in adj[v]:
        if dist[w] < 0:
            dist[w] = dist[v] + 1; dq.append(w)

# ---- the pruned tree the run actually used
sp = L.SpeciesTree()
targets_of = {}
for taxon, held in members.items():
    _, sisters = fragments_and_sisters(held)
    T = []
    for sis in sisters:
        sis = {g for g in sis if g in sp.leaf_of}
        if not sis:
            continue
        E = sp.leaf_of[next(iter(sis))]
        for g in sis:
            E = sp.lca(E, sp.leaf_of[g])
        T.append(E)
    targets_of[taxon] = sorted(set(T))

taxon_of = {g: tn for tn, gs in members.items() for g in gs}
path = f"{out}/placements_ani.tsv" if os.path.exists(f"{out}/placements_ani.tsv") else f"{out}/placements.tsv"
rows = list(csv.DictReader(open(path), delimiter="\t"))

COLS = ["cell", "keep", "seed", "n_backbone", "n_families", "rank", "taxon", "genome",
        "call", "called_new", "steps", "tier", "right", "nearest_relative_nodes",
        "red", "spread", "n_families_hit"]
new = not os.path.exists(results)
fh = open(results, "a")
if new:
    fh.write("\t".join(COLS) + "\n")

n_scored = n_right = 0
for r in rows:
    g = r["votu"]
    taxon = taxon_of.get(g)
    if taxon is None:
        continue                                   # not one of this batch's queries
    rank = rank_of[taxon]
    T = targets_of[taxon]
    if not T:
        tier, steps, right = "no_surviving_relative", "", ""
    else:
        u = int(r["node"])
        best = None
        for E in T:
            w = sp.lca(u, E)
            # inside the clade counts as arrived: depth *within* it is not distance away from it
            s = 0 if w == E else (sp.depth[u] - sp.depth[w]) + (sp.depth[E] - sp.depth[w])
            if best is None or s < best[0]:
                best = (s, w, E)
        steps, w, E = best
        tier = ("inside" if w == E else "adjacent" if steps <= ADJACENT
                else "near" if steps <= NEAR else "far")
        right = 1 if tier in ("inside", "adjacent") else 0
        n_scored += 1; n_right += right
    call = (r.get(f"call_{rank.lower()}") or "").rstrip("*") or "NEW"
    fh.write("\t".join(str(x) for x in [
        cell["label"], cell["keep"], cell["seed"], cell["n_backbone"], cell["n_families"],
        rank, taxon, g, call, int(call == "NEW"), steps, tier, right,
        dist[leaf_full[g]] if g in leaf_full else "",
        r.get("red", ""), r.get("spread", ""), r.get("n_families", "")]) + "\n")
fh.close()
print(f"{cell['label']}: {n_scored} scored, right neighbourhood {n_right}/{n_scored}"
      f"{'' if n_scored else ''} -> {results}")
