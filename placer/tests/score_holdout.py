#!/usr/bin/env python3
"""Score a clade-holdout run.

Two questions, scored separately:

  recognised as new    did the call at the held-out rank come back NEW, rather than borrowing the
                       name of an existing taxon?
  right neighbourhood  did the genome land next to the relatives it actually has?

The second question is asked *topologically*, by counting nodes. Two earlier versions of this
scorer got it wrong and both are worth remembering:

  by parent rank   "does the call match the held-out taxon's parent rank" is meaningless whenever
                   that parent is unnamed, which for phage families it usually is.
  by distance      branch-length (patristic) distance is unusable on this tree: root-to-tip lengths
                   span 2.4 to 13.1. A query that attaches at the *base* of a long-branched clade is
                   further from every one of its own relatives than from an unrelated genome in a
                   shallower clade nearby, so a placement sitting exactly inside the correct clade
                   scored as "far away".

So: on the *full* backbone the held-out taxon's closest relatives are the tips of its sister clade
(plus anything else inside its own MRCA). Those genomes all survive in the pruned tree, and a
correct placement is one that lands inside, or within a node or two of, the clade they form.

usage: score_holdout.py <holdout_data_dir> <run_out_dir> [--quiet]
"""
import csv, json, os, sys
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "placer"))
data, out = sys.argv[1], sys.argv[2]
os.environ["PLACER_DATA"] = data
import config, lvl2_common as L

ADJACENT, NEAR = 3, 10                       # nodes: inside/adjacent counts as right, near is close
info = json.load(open(f"{data}/holdout.json"))
rank, taxon, held = info["rank"], info["taxon"], set(info["genomes"])
FULL = os.environ.get("PLACER_FULL_DATA", "/home/n10461116/git/plover/placer/data")
full_tax = {r["Accession"]: r for r in csv.DictReader(open(f"{FULL}/tables/taxonomy.tsv"), delimiter="\t")}

# ---- the true closest relatives, read off the full backbone
# A taxon is often not monophyletic -- Autographivirales and friends are scattered over the tree.
# We treat it as the user does: every genome carrying the name really is that taxon. So the taxon is
# broken into its maximal all-held clades ("fragments"), and each fragment's own sister clade is a
# legitimate set of true relatives. A placement is scored against the nearest of them.
ft = L.parse_tree(open(f"{FULL}/species_tree/output_rooted.treefile").read().strip())
tips = [set() for _ in ft["ch"]]
for v in L.postorder(ft):
    tips[v] = {ft["lab"][v]} if not ft["ch"][v] else set().union(*(tips[c] for c in ft["ch"][v]))
blocks, stack = [], [ft["root"]]
while stack:                                              # maximal clades made only of held genomes
    v = stack.pop()
    if tips[v] and tips[v] <= held:
        blocks.append(v)
    else:
        stack.extend(ft["ch"][v])
sisters = []
for b in blocks:
    u, sis = b, set()
    while ft["par"][u] >= 0 and not sis:                   # climb past fully-held neighbours
        sis = tips[ft["par"][u]] - tips[u] - held
        u = ft["par"][u]
    if sis:
        sisters.append(sis)
expected = set().union(*sisters) if sisters else set()
monophyletic = len(blocks) == 1
sister_names = Counter(full_tax[g]["Family"] if g in full_tax else "?" for g in expected)

# ---- the pruned tree the run actually used
sp = L.SpeciesTree()
expected = {g for g in expected if g in sp.leaf_of}
targets = []                                               # one MRCA per fragment's sister set
for sis in sisters:
    sis = {g for g in sis if g in sp.leaf_of}
    if not sis:
        continue
    E = sp.leaf_of[next(iter(sis))]
    for g in sis:
        E = sp.lca(E, sp.leaf_of[g])
    targets.append(E)
targets = sorted(set(targets))
E0 = targets[0]
purity = sum(len(set(sp.below[E]) & expected) for E in targets) / sum(len(sp.below[E]) for E in targets)
tx = {r["Accession"]: r for r in csv.DictReader(open(config.TAXONOMY), delimiter="\t")}


def describe(v):
    """what the clade at v is made of -- unnamed genomes are counted, never skipped"""
    below = sp.below[v]
    c = Counter((tx[g]["Family"] if g in tx and tx[g]["Family"] not in ("", "Unclassified") else "unnamed")
                for g in below)
    return f"{len(below)} tips: " + ", ".join(f"{k} {n}" for k, n in c.most_common(3))


path = f"{out}/placements_ani.tsv" if os.path.exists(f"{out}/placements_ani.tsv") else f"{out}/placements.tsv"
rows = list(csv.DictReader(open(path), delimiter="\t"))
S, detail = Counter(), []
for r in rows:
    call = (r.get(f"call_{rank.lower()}") or "").rstrip("*") or "NEW"
    u = int(r["node"])
    best = None
    for E in targets:                                      # nearest fragment's sister clade wins
        w = sp.lca(u, E)
        # inside the clade counts as arrived: depth *within* it is not distance away from it
        steps = 0 if w == E else (sp.depth[u] - sp.depth[w]) + (sp.depth[E] - sp.depth[w])
        if best is None or steps < best[0]:
            best = (steps, w, E)
    steps, w, E = best
    where = ("inside it" if w == E else
             f"{sp.depth[E] - sp.depth[u]} node(s) above it" if w == u else f"{steps} nodes away")
    tier = ("inside the true sister clade" if w == E else
            "adjacent to it" if steps <= ADJACENT else
            "near it" if steps <= NEAR else "far away")
    S[(tier, call == "NEW")] += 1
    detail.append((r["votu"], call, steps, where, describe(u), r["red"], r["spread"], r["n_families"]))

n = len(rows)
dists = sorted(d[2] for d in detail)
right = sum(v for (t, _), v in S.items() if t in ("inside the true sister clade", "adjacent to it"))
print(f"{rank} {taxon}: {len(held)} held out, {n} placed"
      f"{'' if monophyletic else f'  [scattered over {len(blocks)} places on the backbone]'}")
print(f"  true closest relatives: {len(expected)} genomes -- "
      + ", ".join(f"{k} ({v})" for k, v in sister_names.most_common(3))
      + f"; {len(targets)} sister clade(s), {sum(len(sp.below[E]) for E in targets)} tips ({purity:.0%} pure)")
for tier in ("inside the true sister clade", "adjacent to it", "near it", "far away"):
    tot = S[(tier, True)] + S[(tier, False)]
    if tot:
        print(f"   {tot:3d} ({tot/n:4.0%})  {tier:28s} ({S[(tier, True)]} called new, "
              f"{S[(tier, False)]} given an existing name)")
print(f"  median distance to that clade: {dists[n // 2]} nodes  (adjacent = within {ADJACENT})")
print(f"  RIGHT NEIGHBOURHOOD {right}/{n}   CALLED NEW {sum(v for (t, isnew), v in S.items() if isnew)}/{n}")
if "--quiet" not in sys.argv:
    for v, c, steps, where, clade, red, spread, nf in sorted(detail):
        print(f"      {v:12s} call={c:22s} {where:20s} landed in [{clade}]  RED={red:>6s} spread={spread:>6s} genes={nf}")
