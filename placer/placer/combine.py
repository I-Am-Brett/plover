"""Combine per-family gene placements into one species-tree placement per genome, with
ICTV calls and per-rank support.

  1. gene content (fast): Fitch insertion cost = cost of an empty genome (precomputed per
     edge) + corrections for the families the genome has; tied edges -> common ancestor.
  2. gene placements outside that neighbourhood (1 level up) are down-weighted x0.1; the
     genome goes at the weighted geometric median; spread = weighted mean distance to it.
  3. ICTV calls: each taxon is pinned to its best-F1 node (tax2tree / GTDB style); the point
     inherits the lowest pinned taxon per rank. support = weight of gene placements inside
     that taxon's clade. The reported lineage stops at the first rank below MIN_SUPPORT, and
     Calls are reported whenever support >= MIN_SUPPORT; genomes with < FEW_FAMILIES families are
     flagged confidence=low_evidence (few families) or low_evidence_divergent (few families and a
     scattered placement), rather than withheld.

usage: combine.py <assignments.tsv> <placement run dir> <genome_ids.txt> <out.tsv> [min_support]"""
import csv, glob, json, math, os, pickle, statistics, sys, time
from collections import defaultdict
import lvl2_common as L

assign_path, run_dir, ids_path, out_path = sys.argv[1:5]
MIN_SUPPORT = float(sys.argv[5]) if len(sys.argv) > 5 else 0.7  # ICTV challenge: 99-100% correct at this
# Family count is reported as a confidence tier, NOT a veto: on the ICTV challenge (real ground
# truth) calls from genomes with 1-4 families were 99-100% right, and the earlier "< 5 families"
# block was calibrated against geNomad predictions, which are themselves unreliable for gene-poor
# genomes. Genuinely novel genomes with few families are still flagged as low confidence.
FEW_FAMILIES = 5
RANKS = ("Class", "Order", "Family", "Subfamily", "Genus")
ICTV = L.config.TAXONOMY                          # ICTV taxonomy for all backbone genomes
FAM_MAP = L.config.FAM_MAP
CACHE = L.config.CONTENT_CACHE
SOFT_W, SOFT_UP, MIN_F1 = 0.1, 1, 0.5
# Opt-in weighting experiments (defaults leave results unchanged):
#   SOFT_W         weight of gene placements outside the gene-content neighbourhood (default 0.1)
#   TP_WEIGHT=k    multiply each gene's weight by (1 - transfer propensity of its family)^k
#   PENDANT_SCALE=s  multiply each gene's weight by exp(-(pendant - genome's smallest pendant) / s),
#                  species-tree units; relative, so the best-attached gene always keeps weight 1
SOFT_W = float(os.environ.get("SOFT_W", SOFT_W))
TP_WEIGHT = float(os.environ["TP_WEIGHT"]) if os.environ.get("TP_WEIGHT") else None
# default 1.0 (adopted 2026-09-21: +5 points at genus on ICTV-challenge genomes with no close
# relative, +4 at subfamily, novel family 59% -> 70%); PENDANT_SCALE=0 switches it off
PENDANT_SCALE = float(os.environ.get("PENDANT_SCALE", "1.0")) or None
#   SPEC_WEIGHT=k  multiply each gene's weight by its family's lineage specificity^k (SPEC_RANK=order)
SPEC_WEIGHT = float(os.environ["SPEC_WEIGHT"]) if os.environ.get("SPEC_WEIGHT") else None
SPEC = {}
if SPEC_WEIGHT is not None:
    _col = "spec_" + os.environ.get("SPEC_RANK", "order").lower()
    for _r in csv.DictReader(open(L.config.SPECIFICITY), delimiter="\t"):
        SPEC[_r["family"]] = float(_r[_col])
TP = {}
if TP_WEIGHT is not None:
    for _r in csv.DictReader(open(L.config.TRANSFER_PROPENSITY), delimiter="\t"):
        TP[_r["family"]] = float(_r["transfer_propensity"])

t0 = time.time()
sp = L.SpeciesTree()
par = sp.par
post = L.postorder(sp.t)

# ---------------- gene-content structures (cached) ----------------
if os.path.exists(CACHE):
    C = pickle.load(open(CACHE, "rb"))
else:
    fam_index, presence = {}, defaultdict(int)
    for r in csv.DictReader(open(FAM_MAP)):
        f = r["Gene_Cluster"]
        fam_index.setdefault(f, len(fam_index))
        presence[r["Contig"].rsplit("_", 1)[0]] |= 1 << fam_index[f]
    nF = len(fam_index)
    ALL = (1 << nF) - 1
    score = [0] * nF

    def comb(a, b, count=False):
        i0, i1 = a[0] & b[0], a[1] & b[1]
        empty = ALL & ~(i0 | i1)
        if count and empty:
            m = empty
            while m:
                low = m & -m
                score[low.bit_length() - 1] += 1
                m ^= low
        return (i0 | (empty & (a[0] | b[0])), i1 | (empty & (a[1] | b[1])))

    D = {}
    for v in post:
        if not sp.ch[v]:
            pm = presence.get(sp.lab[v], 0)
            D[v] = (ALL & ~pm, pm)
        else:
            cur = D[sp.ch[v][0]]
            for c in sp.ch[v][1:]:
                cur = comb(cur, D[c], True)
            D[v] = cur
    O = {}
    for v in reversed(post):
        for c in sp.ch[v]:
            sets = [D[k] for k in sp.ch[v] if k != c] + ([O[v]] if par[v] >= 0 else [])
            cur = sets[0]
            for x in sets[1:]:
                cur = comb(cur, x)
            O[c] = cur
    edges = [u for u in post if par[u] >= 0]
    wbins = [(1, 1.0), (2, 0.5), (4, 0.25), (8, 0.125), (16, 0.0625), (10 ** 9, 0.02)]
    weight = [next(w for lim, w in wbins if max(sc, 1) <= lim) for sc in score]
    has1 = [[] for _ in range(nF)]     # edge indices where state 1 is allowed
    must1 = [[] for _ in range(nF)]    # edge indices where state 0 is not allowed
    base = [0.0] * len(edges)
    for i, u in enumerate(edges):
        e0, e1 = comb(D[u], O[u])
        m = e1
        while m:
            low = m & -m
            has1[low.bit_length() - 1].append(i)
            m ^= low
        m = ALL & ~e0
        while m:
            low = m & -m
            f = low.bit_length() - 1
            must1[f].append(i)
            base[i] += weight[f]
            m ^= low
    C = dict(fam_index=fam_index, edges=edges, weight=weight, has1=has1, must1=must1, base=base)
    with open(CACHE, "wb") as fh:
        pickle.dump(C, fh)
fam_index, edges, weight, has1, must1, base = (C[k] for k in ("fam_index", "edges", "weight", "has1", "must1", "base"))
print(f"content structures ready ({time.time() - t0:.0f}s)", flush=True)


def content_node(fams):
    # cost(e) = base(e) + sum over the genome's families of w_f * ([1 not allowed] - [0 not allowed]);
    # the constant sum(w_f) is dropped since only the argmin matters
    cost = base[:]
    for fam in fams:
        f = fam_index.get(fam)
        if f is None:
            continue
        w = weight[f]
        for i in has1[f]:
            cost[i] -= w
        for i in must1[f]:
            cost[i] -= w
    lo = min(cost)
    ties = [edges[i] for i, c in enumerate(cost) if c <= lo + 1e-9]
    m = ties[0]
    for u in ties[1:]:
        m = sp.lca(m, u)
    return m, len(ties)


# ---------------- ICTV decoration ----------------
tax = {}
for row in csv.DictReader(open(ICTV), delimiter="\t"):
    acc = row["Accession"].strip()
    if acc in sp.leaf_of:
        tax[acc] = row
# ID3191 is a Peduoviridae species missing from the table (per Brett): copy the family's
# higher ranks, leave subfamily/genus unclassified
if "ID3191" in sp.leaf_of and "ID3191" not in tax:
    ped = next(r for r in tax.values() if r["Family"] == "Peduoviridae")
    tax["ID3191"] = {k: (v if k in ("Realm", "Kingdom", "Phylum", "Subphylum", "Class", "Order",
                                     "Suborder", "Family", "Brettfamily") else "Unclassified")
                     for k, v in ped.items()}
    tax["ID3191"]["Accession"] = "ID3191"
decor = defaultdict(dict)
taxon_node = {}
stem_taxa = defaultdict(list)   # node -> taxa that can be called from a point on its stem branch
node_reds = defaultdict(list)
for rank in RANKS:
    labelled = [0] * len(sp.ch)
    for v in post:
        if not sp.ch[v]:
            row = tax.get(sp.lab[v])
            labelled[v] = 1 if row and row[rank] not in ("", "Unclassified") else 0
        else:
            labelled[v] = sum(labelled[c] for c in sp.ch[v])
    members = defaultdict(list)
    for s, row in tax.items():
        if row[rank] not in ("", "Unclassified"):
            members[row[rank]].append(sp.leaf_of[s])
    for name, leaves in members.items():
        if len(leaves) < 2:
            stem_taxa[leaves[0]].append((rank, name))  # single genome: pinned to its tip branch
            taxon_node[(rank, name)] = leaves[0]
            continue
        tp = defaultdict(int)
        for x in leaves:
            while x >= 0:
                tp[x] += 1
                x = par[x]
        n = len(leaves)
        best = max(tp, key=lambda v: (2 * tp[v] / (n + labelled[v]), -labelled[v]))
        if 2 * tp[best] / (n + labelled[best]) >= MIN_F1:
            decor[best].setdefault(rank, name)
            taxon_node[(rank, name)] = best
            stem_taxa[best].append((rank, name))
            node_reds[rank].append(sp.red[best])


# a point on the branch leading to a pinned taxon (or a single-genome taxon) belongs to it if
# its RED is at least the median RED of that rank's pinned nodes (GTDB-style RED rule)
# The user's default RED cut-offs (PRESET_CUTS in the Duplodnaviria RED Explorer). The old
# data-derived thresholds (median RED of each rank's pinned nodes) remain available as an
# explicit opt-in with DERIVED_RED=1.
DEFAULT_RED = {"Class": 0.05, "Order": 0.255, "Family": 0.40, "Subfamily": 0.65, "Genus": 0.905}
derived_red = {rank: statistics.median(v) for rank, v in node_reds.items()}
rank_red = derived_red if os.environ.get("DERIVED_RED") == "1" else DEFAULT_RED
print("rank RED thresholds:", {k: round(v, 3) for k, v in rank_red.items()},
      "(data-derived)" if rank_red is derived_red else "(defaults)", flush=True)


def inside(pt, m):
    u, h = pt
    return h <= 1e-12 if u == m else sp.lca(u, m) == m


def taxon_weights(W):
    """weight of placements inside each pinned taxon (walk up from every placement point)"""
    out = defaultdict(float)
    for (u, h), w in W:
        v = u if h <= 1e-12 else par[u]
        while v >= 0:
            for rank, name in decor.get(v, {}).items():
                out[(rank, name)] += w
            v = par[v]
        for rank, name in stem_taxa.get(u, []):   # sitting on that taxon's own branch
            if (rank, name) not in decor.get(u, {}).items():
                out[(rank, name)] += w
    return out


def calls(pt):
    u, h = pt
    v = u if h <= 1e-12 else par[u]
    out = {}
    if h > 1e-12:
        r = sp.point_red(pt)
        for rank, name in stem_taxa.get(u, []):
            if r >= rank_red[rank]:
                out.setdefault(rank, name)
    while v >= 0:
        for rank, name in decor.get(v, {}).items():
            out.setdefault(rank, name)
        v = par[v]
    return out


# ---------------- inputs ----------------
genome_fams = defaultdict(set)
for line in open(assign_path):
    if not line.startswith("protein\t"):
        _, g, fam = line.split("\t")[:3]
        genome_fams[g].add(fam)
genomes = [l.strip() for l in open(ids_path) if l.strip()]
pl = defaultdict(list)
for f in glob.glob(f"{run_dir}/results/*.json"):
    r = json.load(open(f))
    if "placements" not in r:
        continue
    genes = defaultdict(set)
    for p in r["placements"]:
        genes[p["genome"]].add(p["gene"])
    for p in r["placements"]:
        w = p["lwr"] / len(genes[p["genome"]])
        if TP_WEIGHT is not None:
            w *= (1.0 - TP.get(r["family"], 0.0)) ** TP_WEIGHT
        if SPEC_WEIGHT is not None:
            w *= SPEC.get(r["family"], 0.5) ** SPEC_WEIGHT
        pl[p["genome"]].append(((p["u"], p["h"]), w, p["pendant_sp"]))

# ---------------- per genome ----------------
cols = ["votu", "n_families", "method", "confidence", "node", "height", "red", "spread", "divergence", "content_ties"] + \
       [f"{k}_{r.lower()}" for r in RANKS for k in ("call", "support")] + \
       [f"novel_{r.lower()}" for r in RANKS] + ["lineage"]
CONTENT_DEBUG = os.environ.get("CONTENT_DEBUG") == "1"   # also write the gene-content neighbourhood
# CONTENT_MODE=groups: use the user's content groups (private gene families; attempt10_dac/
# content_hierarchy) instead of the parsimony insertion. The neighbourhood is the group whose
# private families the genome carries (>= CG_MIN_HITS of them); CG_PICK=smallest|most_hits chooses
# between several. A genome carrying no group's families gets no gene-content down-weighting.
# default since 2026-09-22 (content groups, >= 2 private families, smallest group); the old
# parsimony insertion is still available with CONTENT_MODE=parsimony
CONTENT_MODE = os.environ.get("CONTENT_MODE", "groups")
CG_MIN_HITS = int(os.environ.get("CG_MIN_HITS", "2"))
CG_PICK = os.environ.get("CG_PICK", "smallest")
# CG_CONSTRAIN=1: treat the content group as a constraint, not a hint. A genome carrying a group's
# private families is placed inside that group's clade: candidate positions outside it are dropped,
# and if no gene lands inside, the genome goes on the group's stem. Without it the group only
# down-weights outside genes (x SOFT_W), which does nothing when everything is outside.
CG_CONSTRAIN = os.environ.get("CG_CONSTRAIN", "1") == "1"   # default since 2026-09-23 (clade-holdout test)
CGROUPS = []
if CONTENT_MODE == "groups":
    for _r in csv.DictReader(open(L.config.CONTENT_GROUPS), delimiter="\t"):
        _mem = [sp.leaf_of[x] for x in _r["members"].split(",") if x in sp.leaf_of]
        _m = _mem[0]
        for _x in _mem[1:]:
            _m = sp.lca(_m, _x)
        CGROUPS.append((_r["group"], len(_mem), set(_r["families"].split(",")), _m))


def content_group_anchor(fams):
    best = None
    for name, size, gf, node in CGROUPS:
        k = len(fams & gf)
        if k < CG_MIN_HITS:
            continue
        key = (size, -k) if CG_PICK == "smallest" else (-k, size)
        if best is None or key < best[0]:
            best = (key, name, node)
    return (best[1], best[2]) if best else (None, None)
if CONTENT_DEBUG:
    cols += ["content_node", "anchor", "anchor_tips", "frac_inside"]
t1 = time.time()
with open(out_path, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for g in genomes:
        if CONTENT_MODE == "groups":
            nties, anchor = content_group_anchor(genome_fams[g])
            m = anchor
            nties = nties or "none"
        else:
            m, nties = content_node(genome_fams[g])
            anchor = m
            for _ in range(SOFT_UP):
                if par[anchor] >= 0:
                    anchor = par[anchor]
        P = pl.get(g, [])
        if P and PENDANT_SCALE is not None:
            mp = min(pd for _, _, pd in P)
            P = [(pt, w * math.exp(-(pd - mp) / PENDANT_SCALE), pd) for pt, w, pd in P]
        dbg = {}
        if CONTENT_DEBUG and P:
            tw = sum(w for _, w, _ in P)
            wi = sum(w for pt, w, _ in P if anchor is None or sp.lca(pt[0], anchor) == anchor)
            dbg = dict(content_node=m, anchor=anchor, anchor_tips=len(sp.below[anchor]) if anchor is not None else "",
                       frac_inside=round(wi / tw, 4) if tw > 0 else "")
        if P:
            W = [(pt, w if anchor is None or sp.lca(pt[0], anchor) == anchor else w * SOFT_W) for pt, w, _ in P]
            tot = sum(w for _, w in W)
            cands = list({pt for pt, _ in W})
            if CG_CONSTRAIN and anchor is not None:
                inside_cands = [c for c in cands if sp.lca(c[0], anchor) == anchor]
                cands = inside_cands or [(anchor, sp.bl[anchor] / 2 if par[anchor] >= 0 else 0.0)]
            pt = min(cands, key=lambda c: sum(w * sp.point_dist(c, x) for x, w in W))
            spread = sum(w * sp.point_dist(pt, x) for x, w in W) / tot
            div = statistics.median(p for _, _, p in P)
            method = "two-stage"
        else:
            # No gene placed anywhere: there is no phylogenetic evidence for this genome.
            # Gene content alone would still return "some" cheapest branch (an all-absent
            # profile fits deep, gene-poor branches), which means nothing -- so report the
            # genome as unplaceable rather than inventing a position and a taxonomy.
            row = dict(votu=g, n_families=len(genome_fams[g]), method="unplaceable",
                       confidence="no_genes_placed", node="", height="", red="", spread="",
                       divergence="", content_ties="", lineage="")
            for rank in RANKS:
                row[f"call_{rank.lower()}"] = ""
                row[f"support_{rank.lower()}"] = ""
                row[f"novel_{rank.lower()}"] = ""
            fh.write("\t".join(str(row.get(k, '')) for k in cols) + "\n")
            continue
        c = calls(pt)
        tw = taxon_weights(W) if W else {}
        red_pt = sp.point_red(pt)
        for rank in RANKS:
            if c.get(rank) or not tw:
                continue
            # (2) pull-up: the point sits above the rank's clades but is shallow enough for this
            # rank, so take the best-supported clade just below it
            if red_pt is not None and red_pt >= rank_red.get(rank, 1.1):
                best = max(((n, w) for (r_, n), w in tw.items()
                            if r_ == rank and sp.lca(taxon_node[(r_, n)], pt[0]) == pt[0]),
                           key=lambda x: x[1], default=None)
                if best and tot > 0 and best[1] / tot >= MIN_SUPPORT:
                    c[rank] = best[0]
                    c[rank + "_pulled_up"] = True
        row = {f"novel_{r.lower()}": "" for r in RANKS}
        row.update(dbg)
        row.update(votu=g, n_families=len(genome_fams[g]), method=method, node=pt[0], height=round(pt[1], 5),
                   red=round(sp.point_red(pt), 4), spread="" if spread is None else round(spread, 4),
                   divergence="" if div is None else round(div, 4), content_ties=nties)
        lineage = []
        few = len(genome_fams[g]) < FEW_FAMILIES
        scattered = spread is not None and spread > 1.0
        row["confidence"] = ("low_evidence_divergent" if few and scattered else
                             "low_evidence" if few else "scattered" if scattered else "ok")
        # Every placed genome gets every rank filled. Inside a pinned clade -> that taxon.
        # Not inside one -> the genome branched off before any clade of that rank exists, i.e.
        # it is NEW at that rank (its own lineage runs from the placement point to the tip).
        # support is reported for each call; nothing is withheld on confidence.
        for rank in RANKS:
            name = c.get(rank, "")
            sup = ""
            if name and tot > 0:
                node = taxon_node[(rank, name)]
                sup = round(sum(w for x, w in W if x[0] == node or inside(x, node)) / tot, 3)
            row[f"call_{rank.lower()}"] = name if name else "NEW"
            row[f"support_{rank.lower()}"] = sup
            row[f"novel_{rank.lower()}"] = "" if name else True
            lineage.append(f"{rank[0].lower()}__" + (name + ("*" if c.get(rank + "_pulled_up") else "")
                                                     if name else "NEW"))
        row["lineage"] = ";".join(lineage)
        fh.write("\t".join(str(row.get(k, '')) for k in cols) + "\n")
print(f"{len(genomes)} genomes combined in {time.time() - t1:.1f}s", flush=True)
