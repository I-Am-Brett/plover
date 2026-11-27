#!/usr/bin/env python3
"""Build a backbone of a given SIZE with a set of query genomes removed, for the density curve.

This is build_holdout.py generalised along a second axis. A holdout removes one taxon from the
full backbone; a density cell removes a batch of query taxa *and* subsamples whatever is left
down to `--keep` species, so placement can be scored against a deliberately sparse reference.

The subsample is a NESTED LADDER, not an independent draw. One seeded ordering of every backbone
species is fixed per replicate, and level k keeps the first `--keep` of that ordering which are
not query genomes. Every species retained at 1,000 is therefore also retained at 2,000, so the
levels are paired: a difference between two levels is "the same tree plus N more species", not
two unrelated trees, and the curve is monotone by construction (if it is not, that is a bug).
The ordering is over ALL species, so it is identical across batches; only the query genomes a
batch removes differ, and `--keep` >= the backbone size reproduces the plain clade holdout.

What gets rebuilt is exactly what build_holdout.py rebuilds -- species trees (both), RED, taxonomy,
content groups, the family map, the ANI backbone list, and the reconciliations of every family that
lost a gene. References are NEVER reused: a reference stores its routes as node indices into the
species tree, and every prune renumbers them.

COST: the build itself is quick and gets quicker as the backbone shrinks (36s at 6,280 species,
3s at 500). The expense is downstream: every family that lost a gene needs its reference rebuilt
during placement, and that peaks in the MIDDLE of the ladder, where nearly every family is both
pruned and still large enough to use. Measured on the 6,446 backbone, usable families per level:
500 -> 964, 1,000 -> 1,587, 2,000 -> 2,612, 4,000 -> 3,747, full -> 4,671. Those counts are
written to density.json and must be reported with the curve: part of any accuracy drop at low
density is the tool simply having fewer families to vote with.

usage: build_density.py --queries queries.txt --keep 2000 --seed 1 --out /path/to/cell_data
"""
import argparse, csv, json, os, random, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "placer"))
import config, lvl2_common as L


def write_newick(t, keep, out_path, with_tags=False):
    """Emit the tree over the kept leaves, collapsing unary nodes and summing their branch lengths."""
    ch, lab, bl, tags = t["ch"], t["lab"], t["bl"], t["tags"]
    alive = {}
    for v in L.postorder(t):
        alive[v] = (lab[v] in keep) if not ch[v] else any(alive[c] for c in ch[v])

    def emit(v, extra=0.0):
        kids = [c for c in ch[v] if alive[c]]
        length = bl[v] + extra
        if not ch[v] or not kids:
            name = lab[v] or ""
        elif len(kids) == 1:
            return emit(kids[0], length)          # collapse unary node, keep the path length
        else:
            inner = ",".join(emit(c) for c in kids)
            name = f"({inner})" + (lab[v] or "")
        s = name + (f":{length:.10f}" if t["par"][v] >= 0 else "")
        if with_tags and tags[v]:
            s += "[&&NHX:" + ":".join(f"{k}={x}" for k, x in tags[v].items()) + "]"
        return s

    with open(out_path, "w") as fh:
        fh.write(emit(t["root"]) + ";\n")
    return sum(1 for v in alive if alive[v] and not ch[v])


def leaves_of(t):
    return [t["lab"][v] for v in range(len(t["ch"])) if not t["ch"][v] and t["lab"][v]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queries", required=True,
                    help="file of accessions to hold out as queries, one per line (the batch)")
    ap.add_argument("--keep", type=int, required=True,
                    help="backbone size after subsampling; >= the full size means no subsampling")
    ap.add_argument("--seed", type=int, required=True, help="replicate id; fixes the nested ordering")
    ap.add_argument("--out", required=True)
    ap.add_argument("--data", default=config.DATA)
    ap.add_argument("--reconciliations", default=config.RECONCILIATIONS)
    ap.add_argument("--label", default="", help="free-text cell id recorded in density.json")
    a = ap.parse_args()

    queries = {l.split()[0] for l in open(a.queries) if l.strip() and not l.startswith("#")}

    iq = L.parse_tree(open(os.path.join(a.data, "species_tree", "output_rooted.treefile")).read().strip())
    all_leaves = sorted(leaves_of(iq))
    missing = queries - set(all_leaves)
    if missing:
        raise SystemExit(f"{len(missing)} query accessions are not in the backbone, e.g. "
                         + ", ".join(sorted(missing)[:5]))

    # ---- the nested ladder. One ordering per replicate, over EVERY species, so that the retained
    # set at a given level is the same whichever batch is being queried.
    order = list(all_leaves)
    random.Random(a.seed).shuffle(order)
    pool = [g for g in order if g not in queries]
    if a.keep >= len(pool):
        keep = set(pool)                                   # no subsampling: the plain clade holdout
    else:
        keep = set(pool[:a.keep])
    held = set(all_leaves) - keep                          # queries + everything the ladder dropped
    print(f"density cell {a.label or ''}: keep={len(keep)} of {len(all_leaves)}, "
          f"queries={len(queries)}, dropped by ladder={len(held) - len(queries)}, seed={a.seed}")

    for d in ("species_tree", "tables", "reconciliations", "refs"):
        os.makedirs(f"{a.out}/{d}", exist_ok=True)

    # ---- species trees
    n = write_newick(iq, keep, f"{a.out}/species_tree/output_rooted.treefile")
    sx = L.parse_tree(open(os.path.join(a.data, "species_tree", "inferred_species_tree.newick")).read().strip())
    write_newick(sx, keep, f"{a.out}/species_tree/inferred_species_tree.newick")
    with open(f"{a.out}/species_tree/output_rooted_red.tsv", "w") as fh:
        fh.write("node\tis_tip\tRED\n")                    # empty: RED is recomputed from the pruned tree
    shutil.copy(os.path.join(a.data, "species_tree", "output.iqtree"), f"{a.out}/species_tree/")
    print(f"  species tree pruned to {n} genomes")

    # ---- tables
    tax = list(csv.DictReader(open(os.path.join(a.data, "tables", "taxonomy.tsv")), delimiter="\t"))
    with open(f"{a.out}/tables/taxonomy.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tax[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(r for r in tax if r["Accession"] in keep)
    with open(f"{a.out}/tables/content_groups.tsv", "w") as out:
        rd = csv.reader(open(os.path.join(a.data, "tables", "content_groups.tsv")), delimiter="\t")
        hdr = next(rd); out.write("\t".join(hdr) + "\n")
        mi = hdr.index("members")
        for row in rd:
            mem = [m for m in row[mi].split(",") if m in keep]
            if len(mem) >= 2:
                row[mi] = ",".join(mem); row[1] = str(len(mem))
                out.write("\t".join(row) + "\n")
    with open(f"{a.out}/tables/gene_families_map.csv", "w") as out:
        src = open(os.path.join(a.data, "tables", "gene_families_map.csv"))
        hdr = src.readline(); out.write(hdr)
        gi = hdr.rstrip("\n").split(",").index("Contig")
        for line in src:
            if line.split(",")[gi].rsplit("_", 1)[0] in keep:
                out.write(line)
    for f in ("fam_sizes.txt", "family_transfer_propensity.tsv", "family_specificity.tsv"):
        p = os.path.join(a.data, "tables", f)
        if os.path.exists(p):
            shutil.copy(p, f"{a.out}/tables/")
    with open(f"{a.out}/backbone_genomes.txt", "w") as fh:  # the ANI screen must not see removed genomes
        fh.writelines(l for l in open(os.path.join(a.data, "backbone_genomes.txt"))
                      if os.path.basename(l.strip()).rsplit(".", 1)[0] in keep)
    if not os.path.exists(f"{a.out}/family_hmms"):
        os.symlink(os.path.join(a.data, "family_hmms"), f"{a.out}/family_hmms")

    # ---- reconciliations: prune every family that lost a gene, re-point dead species tags
    pruned_sx = L.parse_tree(open(f"{a.out}/species_tree/inferred_species_tree.newick").read().strip())
    present = {pruned_sx["lab"][v] for v in range(len(pruned_sx["ch"])) if pruned_sx["lab"][v]}
    surviving = {}
    for v in range(len(sx["ch"])):
        lab_v = sx["lab"][v]
        if not lab_v or lab_v in present:
            continue
        p = sx["par"][v]
        while p >= 0 and sx["lab"][p] not in present:
            p = sx["par"][p]
        surviving[lab_v] = sx["lab"][p] if p >= 0 else None
    print(f"  {len(surviving)} species labels re-pointed at surviving ancestors")

    rebuilt = dropped = 0
    untouched = []
    for fn in sorted(os.listdir(a.reconciliations)):
        if not fn.endswith("_reconciliated.nhx"):
            continue
        t = L.parse_tree(open(os.path.join(a.reconciliations, fn)).read().strip())
        leaves = leaves_of(t)
        keep_leaves = {l for l in leaves if l.rsplit("_", 1)[0] in keep}
        if len(keep_leaves) == len(leaves):
            untouched.append(fn)                           # family unchanged: used as-is
            continue
        if len(keep_leaves) < 4:
            dropped += 1                                   # too small to place into
            continue
        for v in range(len(t["ch"])):
            s = t["tags"][v].get("S")
            if s in surviving and surviving[s]:
                t["tags"][v]["S"] = surviving[s]
        write_newick(t, keep_leaves, f"{a.out}/reconciliations/{fn}", with_tags=True)
        rebuilt += 1

    # unaffected families get their ORIGINAL reconciliation symlinked, never their prebuilt
    # reference: references carry node indices and the prune renumbered every node.
    linked = 0
    for fn in untouched:
        dst = f"{a.out}/reconciliations/{fn}"
        if not os.path.exists(dst):
            os.symlink(os.path.join(a.reconciliations, fn), dst)
            linked += 1
    n_fam = len(os.listdir(f"{a.out}/reconciliations"))
    print(f"  families: {rebuilt} pruned, {linked} unchanged, {dropped} dropped (<4 leaves) -> "
          f"{n_fam} usable; references are rebuilt on demand")

    json.dump(dict(label=a.label, keep=a.keep, seed=a.seed, n_backbone=n, n_families=n_fam,
                   n_families_dropped=dropped, queries=sorted(queries), retained=sorted(keep)),
              open(f"{a.out}/density.json", "w"), indent=1)
    print(f"done: {a.out}")


if __name__ == "__main__":
    main()
