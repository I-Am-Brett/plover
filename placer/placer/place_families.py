"""Place new-genome proteins into each family's species-tree-scaled gene tree.

Per family (built once, cached in placement/common/placement_refs/<fam>/):
  lvl2.nwk   full reconciled gene tree, branch lengths = reconciled species-tree path x family speed
  ref.fasta  BMGE-trimmed reference alignment (all-gap columns dropped)
  ref.hmm    HMM with one match state per reference column (for hmmalign)
  edges.json unrooted split -> species-tree route, to map placements back
Per run: hmmalign the assigned query proteins, EPA-ng (LG+G4, family alpha, lengths fixed),
map each placement to a species-tree point (node, height above node).

usage: place_families.py <assignments.tsv> <proteins.faa> <outdir> <chunk> <n_chunks>"""
import json, os, statistics, subprocess, sys
from collections import defaultdict
import lvl2_common as L

assign_path, prot_path, outdir, chunk, n_chunks = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
TOOL_HMMBUILD, TOOL_HMMALIGN, TOOL_EPA_NG = (L.config.tool(t) for t in ("hmmbuild", "hmmalign", "epa-ng"))
REFS = L.config.REFS                              # per-family reference sets (shipped prebuilt)
REFS = os.environ.get("REFS_DIR", REFS)  # separate cache for model variants (e.g. TRANSFER_FIX)
# GeneRax tags transfers as H=Y@donor@recipient, so the original `== "Y"` test never matched and
# every transfer branch was mapped as a vertical recipient->LCA->donor path. TRANSFER_FIX=1 maps
# the recipient branch to a stub on the recipient's stem instead (the intended design). Off by
# default so existing caches and validated results stay reproducible; use with its own REFS_DIR.
TRANSFER_FIX = os.environ.get("TRANSFER_FIX") == "1"
MIN_QUERY_RESIDUES = 10

# CHUNK_FILE: one line per unit of work, "family<TAB>first_query<TAB>n_queries" (see chunking.py).
# A large family is split into several query ranges, each written as its own result file, so no
# single family can set the wall-clock. Without it, the old chunk/n_chunks split is used.
CHUNK = os.environ.get("CHUNK_FILE")
ranges = {}
if CHUNK:
    for line in open(CHUNK):
        if line.strip():
            f, start, take = line.split("\t")
            ranges.setdefault(f, []).append((int(start), int(take)))
by_fam = defaultdict(list)
for line in open(assign_path):
    if line.startswith("protein\t"):
        continue
    prot, genome, fam = line.split("\t")[:3]
    by_fam[fam].append(prot)
# Balance the chunks by expected work (queries x reference size), not by family count:
# otherwise one worker draws all the giant families and the rest idle. Greedy longest-
# processing-time: biggest jobs first, each to the least-loaded chunk.
_size = {f: int(n) for f, n, _ in (l.split() for l in open(L.config.FAM_SIZES))}
_cost = {f: len(q) * max(_size.get(f, 100), 1) for f, q in by_fam.items()}
_load = [0] * n_chunks
_mine = []
for f in sorted(by_fam, key=lambda f: -_cost[f]):
    k = min(range(n_chunks), key=lambda i: _load[i])
    _load[k] += _cost[f]
    if k == chunk:
        _mine.append(f)
fams = sorted(_mine, key=lambda f: -_cost[f])
if CHUNK:
    fams = [f for f in sorted(ranges, key=lambda f: -_cost.get(f, 0)) if f in by_fam]
# QUEUE=1: ignore the static split; every worker walks ALL families biggest-first and claims each one
# (atomic mkdir in <outdir>/claims) before working on it -- no idle workers, no two workers on one
# family. After a crash, delete <outdir>/claims for unfinished families and restart.
QUEUE = os.environ.get("QUEUE") == "1"
if QUEUE:
    fams = sorted(by_fam, key=lambda f: -_cost[f])
only = os.environ.get("FAMS_FILE")  # optional: restrict to these families (one per line)
if only:
    keep = {l.strip() for l in open(only) if l.strip()}
    fams = [f for f in fams if f in keep]
wanted = {p for f in fams for p in by_fam[f]}
proteins = {k: v.replace("*", "") for k, v in L.read_fasta(prot_path).items() if k in wanted}

sp = L.SpeciesTree()
rec = L.RecSpeciesMap(sp)
pm = L.partition_models()
median_alpha = statistics.median(a for a, _ in pm.values())
median_speed = statistics.median(s for _, s in pm.values())
fam_path = {f: p for f, n, p in (l.split() for l in open(L.config.FAM_SIZES))}
os.makedirs(f"{outdir}/results", exist_ok=True)


def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    return r.stdout


def leafset(t, v):
    out, st = [], [v]
    while st:
        x = st.pop()
        if t["ch"][x]:
            st.extend(t["ch"][x])
        else:
            out.append(t["lab"][x])
    return frozenset(out)


def canon(side, allL):
    other = allL - side
    return min(side, other, key=lambda s: (len(s), min(s)))


def build_ref(fam):
    d = f"{REFS}/{fam}"
    if os.path.exists(f"{d}/edges.json"):
        return d
    os.makedirs(d, exist_ok=True)
    alpha, rate = pm.get(fam, (median_alpha, median_speed))
    t = L.parse_tree(open(f"{L.config.RECONCILIATIONS}/family_{fam}_reconciliated.nhx").read().strip())
    ch, par, tags, lab, root = t["ch"], t["par"], t["tags"], t["lab"], t["root"]
    route, glen = {}, {}
    for c in L.postorder(t):
        g = par[c]
        if g < 0:
            continue
        A, B = tags[c]["S"], tags[g]["S"]
        is_t = tags[g].get("H", "N").startswith("Y") if TRANSFER_FIX else tags[g].get("H") == "Y"
        ev = "D" if tags[g].get("D") == "Y" else ("T" if is_t else "S")
        if ev == "S":
            r = sp.path(rec.point(A), rec.point(B))
        elif ev == "T" and not rec.inside(A, B):
            r = rec.extension(A)
        else:
            r = sp.path(rec.point(A), rec.point(B)) + rec.extension(B)
        if not r:
            r = [(rec.point(A), 0.0, 0.0)]
        route[c] = r
        glen[c] = max(rate * L.route_len(r), 1e-6)
    allL = leafset(t, root)
    rch = ch[root]
    edges = {}
    for v in L.postorder(t):
        if v == root:
            continue
        if par[v] == root and len(rch) == 2:
            if v != rch[0]:
                continue
            r, gl = route[v] + L.reverse_route(route[rch[1]]), glen[v] + glen[rch[1]]
        else:
            r, gl = route[v], glen[v]
        side = leafset(t, v)
        edges["|".join(sorted(canon(side, allL)))] = dict(bottom=sorted(side), route=r, glen=gl)

    def nwk(v):
        if not ch[v]:
            return f"{lab[v]}:{glen[v]:.10f}"
        return "(" + ",".join(nwk(c) for c in ch[v]) + ")" + (f":{glen[v]:.10f}" if v != root else "")

    with open(f"{d}/lvl2.nwk", "w") as fh:
        fh.write(nwk(root) + ";\n")
    aln = L.read_fasta(fam_path[fam])
    names = [lab[v] for v in L.postorder(t) if not ch[v]]
    ncol = len(aln[names[0]])
    keep = [i for i in range(ncol) if any(aln[n][i] not in "-X?" for n in names)]
    with open(f"{d}/ref.fasta", "w") as fh:
        for n in names:
            fh.write(f">{n}\n{''.join(aln[n][i] for i in keep)}\n")
    w = max(len(n) for n in names) + 1
    with open(f"{d}/ref.sto", "w") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for n in names:
            fh.write(n.ljust(w) + "".join(aln[n][i] for i in keep).replace("-", ".") + "\n")
        fh.write("#=GC RF".ljust(w) + "x" * len(keep) + "\n//\n")
    run(f"{TOOL_HMMBUILD} --hand --amino {d}/ref.hmm {d}/ref.sto")
    os.remove(f"{d}/ref.sto")
    with open(f"{d}/meta.json", "w") as fh:
        json.dump(dict(alpha=alpha, rate=rate, n_ref=len(names), n_cols=len(keep),
                       speed_from_iqtree=fam in pm), fh)
    with open(f"{d}/edges.json", "w") as fh:
        json.dump(edges, fh)
    return d


if QUEUE:
    os.makedirs(f"{outdir}/claims", exist_ok=True)
for fam in fams:
  for _start, _take in (ranges.get(fam, [(0, len(by_fam[fam]))]) if CHUNK else [(0, len(by_fam[fam]))]):
      tag = fam if not CHUNK or (_start == 0 and _take >= len(by_fam[fam])) else f"{fam}__{_start}"
      out_json = f"{outdir}/results/{tag}.json"
      if os.path.exists(out_json):
          continue
      if QUEUE:
          try:
              os.mkdir(f"{outdir}/claims/{tag}")
          except FileExistsError:
              continue
      try:
          d = build_ref(fam)
          meta = json.load(open(f"{d}/meta.json"))
          edges = {tuple(k.split("|")): v for k, v in json.load(open(f"{d}/edges.json")).items()}
          work = f"{outdir}/work/{tag}"
          os.makedirs(work, exist_ok=True)
          with open(f"{work}/q_full.faa", "w") as fh:
              for p in by_fam[fam][_start:_start + _take]:
                  fh.write(f">{p}\n{proteins[p]}\n")
          run(f"{TOOL_HMMALIGN} --amino --outformat afa -o {work}/q.afa {d}/ref.hmm {work}/q_full.faa")
          n_keep = 0
          with open(f"{work}/q.fasta", "w") as fh:
              for n, s in L.read_fasta(f"{work}/q.afa").items():
                  s = "".join(c for c in s if c.isupper() or c == "-")
                  if len(s) != meta["n_cols"]:
                      raise RuntimeError(f"hmmalign width {len(s)} != {meta['n_cols']}")
                  if sum(c != "-" for c in s) >= MIN_QUERY_RESIDUES:
                      fh.write(f">{n}\n{s}\n"); n_keep += 1
          if n_keep == 0:
              res = dict(family=fam, skipped="no query aligned")
          else:
              run(f"{TOOL_EPA_NG} --ref-msa {d}/ref.fasta --tree {d}/lvl2.nwk --query {work}/q.fasta "
                  f"--model 'LG+G4{{{meta['alpha']}}}' --outdir {work} --threads 1 --redo")
              jp = json.load(open(f"{work}/epa_result.jplace"))
              jt = L.parse_tree(jp["tree"])
              jall = leafset(jt, jt["root"])
              jedge = {jt["en"][v]: leafset(jt, v) for v in L.postorder(jt) if jt["en"][v] is not None and v != jt["root"]}
              placements, unmapped = [], 0
              rate = meta["rate"]
              for pq in jp["placements"]:
                  gene = pq["n"][0] if "n" in pq else pq["nm"][0][0]
                  for row in pq["p"]:
                      rd = dict(zip(jp["fields"], row))
                      side = jedge[rd["edge_num"]]
                      e = edges.get(tuple(sorted(canon(side, jall))))
                      if e is None:
                          unmapped += 1
                          continue
                      gl = e["glen"]
                      s_gene = rd["distal_length"] if side == frozenset(e["bottom"]) else gl - rd["distal_length"]
                      pt = L.point_on_route([tuple(x) for x in e["route"]], min(max(s_gene, 0.0), gl) / rate)
                      placements.append(dict(gene=gene, genome=gene.rsplit("_", 1)[0], u=pt[0], h=pt[1],
                                             lwr=rd["like_weight_ratio"], pendant_sp=rd["pendant_length"] / rate))
              res = dict(family=fam, n_query=_take, n_aligned=n_keep, unmapped=unmapped,
                         speed_from_iqtree=meta["speed_from_iqtree"], placements=placements)
      except Exception as ex:
          res = dict(family=fam, error=str(ex)[-1500:])
      with open(out_json + ".tmp", "w") as fh:
          json.dump(res, fh)
      os.replace(out_json + ".tmp", out_json)
      print(fam, "error" if "error" in res else "ok", flush=True)
