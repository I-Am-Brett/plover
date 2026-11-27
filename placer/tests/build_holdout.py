#!/usr/bin/env python3
"""Build a reference set with one whole taxon removed, for the clade-holdout benchmark.

Leave-one-species-out cannot test novelty: the species' own relatives stay in the tree. This
removes *every* genome of a taxon (e.g. a family) from the backbone, so re-placing its members
asks the real question: does the tool see a new taxon, and does it put it next to the right
relatives?

What gets rebuilt:
  species tree    both the IQ-TREE (coordinates, RED) and the SpeciesRax tree (reconciliation
                  labels) are pruned; RED is recomputed from the pruned tree (an empty RED table
                  is written, and lvl2_common's standard rule fills every node)
  taxonomy        held-out genomes dropped, so no name can leak back through the labels
  content groups  held-out genomes dropped from each group's membership
  family map      held-out genomes dropped (gene content is recomputed from it)
  reconciliations pruned per family: held-out genes removed, unary nodes collapsed, and any
                  species tag naming a removed genome re-pointed at its nearest surviving ancestor
  references      families that contained held-out genes are rebuilt from the pruned
                  reconciliation by place_families' own build_ref; the rest are symlinked

usage: build_holdout.py --rank Family --taxon Steigviridae --out /path/to/holdout_data
"""
import argparse, csv, json, os, re, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "placer"))
import config, lvl2_common as L


def parse_newick_tree(text):
    return L.parse_tree(text)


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", default="Family")
    ap.add_argument("--taxon", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--data", default=config.DATA)
    ap.add_argument("--reconciliations", default=config.RECONCILIATIONS)
    a = ap.parse_args()

    tax = list(csv.DictReader(open(os.path.join(a.data, "tables", "taxonomy.tsv")), delimiter="\t"))
    held = {r["Accession"] for r in tax if r[a.rank] == a.taxon}
    if not held:
        raise SystemExit(f"no genomes with {a.rank} = {a.taxon}")
    print(f"holding out {len(held)} genomes of {a.rank} {a.taxon}")
    os.makedirs(f"{a.out}/species_tree", exist_ok=True)
    os.makedirs(f"{a.out}/tables", exist_ok=True)
    os.makedirs(f"{a.out}/reconciliations", exist_ok=True)
    os.makedirs(f"{a.out}/refs", exist_ok=True)

    # ---- species trees
    iq = parse_newick_tree(open(os.path.join(a.data, "species_tree", "output_rooted.treefile")).read().strip())
    keep = {l for l in (iq["lab"][v] for v in range(len(iq["ch"])) if not iq["ch"][v]) if l and l not in held}
    n = write_newick(iq, keep, f"{a.out}/species_tree/output_rooted.treefile")
    sx = parse_newick_tree(open(os.path.join(a.data, "species_tree", "inferred_species_tree.newick")).read().strip())
    write_newick(sx, keep, f"{a.out}/species_tree/inferred_species_tree.newick")
    with open(f"{a.out}/species_tree/output_rooted_red.tsv", "w") as fh:
        fh.write("node\tis_tip\tRED\n")        # empty: RED is recomputed from the pruned tree
    shutil.copy(os.path.join(a.data, "species_tree", "output.iqtree"), f"{a.out}/species_tree/")
    print(f"  species tree pruned to {n} genomes")

    # ---- tables
    with open(f"{a.out}/tables/taxonomy.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tax[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(r for r in tax if r["Accession"] not in held)
    with open(f"{a.out}/tables/content_groups.tsv", "w") as out:
        rd = csv.reader(open(os.path.join(a.data, "tables", "content_groups.tsv")), delimiter="\t")
        hdr = next(rd); out.write("\t".join(hdr) + "\n")
        mi = hdr.index("members")
        for row in rd:
            mem = [m for m in row[mi].split(",") if m not in held]
            if len(mem) >= 2:
                row[mi] = ",".join(mem); row[1] = str(len(mem))
                out.write("\t".join(row) + "\n")
    with open(f"{a.out}/tables/gene_families_map.csv", "w") as out:
        src = open(os.path.join(a.data, "tables", "gene_families_map.csv"))
        hdr = src.readline(); out.write(hdr)
        gi = hdr.rstrip("\n").split(",").index("Contig")
        for line in src:
            if line.split(",")[gi].rsplit("_", 1)[0] not in held:
                out.write(line)
    for f in ("fam_sizes.txt", "family_transfer_propensity.tsv", "family_specificity.tsv"):
        p = os.path.join(a.data, "tables", f)
        if os.path.exists(p):
            shutil.copy(p, f"{a.out}/tables/")
    with open(f"{a.out}/backbone_genomes.txt", "w") as fh:   # the ANI screen must not see the held-out genomes
        fh.writelines(l for l in open(os.path.join(a.data, "backbone_genomes.txt"))
                      if os.path.basename(l.strip()).rsplit(".", 1)[0] not in held)
    os.symlink(os.path.join(a.data, "family_hmms"), f"{a.out}/family_hmms")

    # ---- reconciliations: prune the families that contain held-out genes
    # Any species label the reconciliations use must still exist in the pruned tree. A label
    # disappears either because its clade was entirely held out, or because pruning collapsed the
    # node (it had one surviving child). Both are re-pointed at the nearest label that survived.
    pruned_sx = parse_newick_tree(open(f"{a.out}/species_tree/inferred_species_tree.newick").read().strip())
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
    rebuilt = 0
    for fn in sorted(os.listdir(a.reconciliations)):
        if not fn.endswith("_reconciliated.nhx"):
            continue
        fam = fn[len("family_"):-len("_reconciliated.nhx")]
        text = open(os.path.join(a.reconciliations, fn)).read().strip()
        t = parse_newick_tree(text)
        leaves = [t["lab"][v] for v in range(len(t["ch"])) if not t["ch"][v] and t["lab"][v]]
        gone = {l for l in leaves if l.rsplit("_", 1)[0] in held}
        if not gone:
            continue                                   # family untouched: its shipped reference stands
        keep_leaves = set(leaves) - gone
        if len(keep_leaves) < 4:
            rebuilt += 1                               # too small to place into; skipped below
            continue
        for v in range(len(t["ch"])):                  # re-point species tags of removed genomes
            s = t["tags"][v].get("S")
            if s in surviving and surviving[s]:
                t["tags"][v]["S"] = surviving[s]
        write_newick(t, keep_leaves, f"{a.out}/reconciliations/{fn}", with_tags=True)
        rebuilt += 1
    print(f"  reconciliations pruned for {rebuilt} families (the rest are unchanged)")

    # ---- references must NOT be reused: a reference stores its routes as node indices into the
    # species tree, and pruning renumbers every node. Every family's reference is therefore rebuilt
    # against the pruned tree, on demand, from its reconciliation — so unaffected families get their
    # original reconciliation symlinked here rather than their prebuilt reference.
    pruned = {fn[len("family_"):-len("_reconciliated.nhx")] for fn in os.listdir(f"{a.out}/reconciliations")}
    linked = 0
    for fn in os.listdir(a.reconciliations):
        if fn.endswith("_reconciliated.nhx") and fn[len("family_"):-len("_reconciliated.nhx")] not in pruned:
            os.symlink(os.path.join(a.reconciliations, fn), f"{a.out}/reconciliations/{fn}")
            linked += 1
    print(f"  reconciliations: {len(pruned)} pruned, {linked} unchanged; references are rebuilt on demand")
    with open(f"{a.out}/holdout.json", "w") as fh:
        json.dump(dict(rank=a.rank, taxon=a.taxon, genomes=sorted(held), n_backbone_after=n), fh, indent=2)
    print(f"done: {a.out}")


if __name__ == "__main__":
    main()
