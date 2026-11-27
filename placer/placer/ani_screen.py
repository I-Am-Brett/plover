"""ANI screen (GTDB-Tk style): genomes that are near-identical to a backbone genome inherit
its ICTV lineage, down to species; everything else keeps its PloverPlacer placement call.

A genome qualifies when its best skani hit to the backbone has ANI >= MIN_ANI (default 95, the
ICTV species demarcation) and covers >= MIN_AF % of the query (default 60, user-set). For each rank the hit
names a taxon, that name replaces the placement's call; ranks the hit leaves Unclassified keep
the placement call. Genomes no gene could be placed for are rescued the same way.

usage: ani_screen.py <skani.tsv> <placements.tsv> <out.tsv> [--prefix P] [--min-ani 95] [--min-af 60]
  --prefix: added to the query file's basename to form the genome ID used in placements.tsv
"""
import argparse, csv, os
import lvl2_common as L

ap = argparse.ArgumentParser()
ap.add_argument("skani"); ap.add_argument("placements"); ap.add_argument("out")
ap.add_argument("--prefix", default="")
ap.add_argument("--min-ani", type=float, default=95.0)
ap.add_argument("--min-af", type=float, default=60.0)
a = ap.parse_args()

RANKS = ("Class", "Order", "Family", "Subfamily", "Genus", "Species")
TAX = L.config.TAXONOMY
sp = L.SpeciesTree()
tx = {r["Accession"]: r for r in csv.DictReader(open(TAX), delimiter="\t") if r["Accession"] in sp.leaf_of}
named = lambda v: v not in ("", "Unclassified")

best = {}
with open(a.skani) as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in fh:
        x = line.rstrip("\n").split("\t")
        q = a.prefix + os.path.basename(x[ix["Query_file"]]).rsplit(".", 1)[0]
        ref = os.path.basename(x[ix["Ref_file"]]).rsplit(".", 1)[0]
        ani, af = float(x[ix["ANI"]]), float(x[ix["Align_fraction_query"]])
        if ref in tx and ani >= a.min_ani and af >= a.min_af and (q not in best or (ani, af) > best[q][:2]):
            best[q] = (ani, af, ref)

rows = list(csv.DictReader(open(a.placements), delimiter="\t"))
cols = list(rows[0].keys())
for c in ("call_species", "ani_hit", "ani", "ani_af"):
    if c not in cols:
        cols.append(c)
n_hit = n_rescued = 0
changed = {r: 0 for r in RANKS}
for r in rows:
    r.setdefault("call_species", "")
    r["ani_hit"] = r["ani"] = r["ani_af"] = ""
    b = best.get(r["votu"])
    if not b:
        continue
    ani, af, ref = b
    t = tx[ref]
    n_hit += 1
    r["ani_hit"], r["ani"], r["ani_af"] = ref, f"{ani:.2f}", f"{af:.1f}"
    if r["method"] == "unplaceable":
        n_rescued += 1
        r.update(method="ani", node=sp.leaf_of[ref], height=0.0, red=1.0, spread="", divergence="")
        for rank in RANKS[:-1]:
            r[f"call_{rank.lower()}"] = "NEW"; r[f"support_{rank.lower()}"] = ""; r[f"novel_{rank.lower()}"] = ""
    else:
        r["method"] = r["method"] + "+ani"
    r["confidence"] = "ani"
    for rank in RANKS:
        if named(t[rank]):
            old = r.get(f"call_{rank.lower()}", "").rstrip("*")
            if old != t[rank]:
                changed[rank] += 1
            r[f"call_{rank.lower()}"] = t[rank]
            if rank != "Species":
                r[f"support_{rank.lower()}"] = "ani"; r[f"novel_{rank.lower()}"] = ""
    r["lineage"] = ";".join(f"{rk[0].lower()}__{r.get(f'call_{rk.lower()}', '') or 'NEW'}" for rk in RANKS)
with open(a.out, "w") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print(f"ANI screen (ANI >= {a.min_ani}, AF >= {a.min_af}%): {n_hit} of {len(rows)} genomes have a qualifying "
      f"backbone hit; {n_rescued} of them were unplaceable. Calls changed per rank: {changed}")
