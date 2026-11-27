"""Shared machinery for the species-tree-scaled ("level 2") gene tree placement prototype.

Species-tree coordinates: the rooted IQ-TREE branch-length tree of the
0.6conf_5spr_lock0.4red run. A "point" is (node u, h) = height h above node u
on the edge from u to its parent (0 <= h <= bl[u]).
"""
import os
import re
import sys

sys.setrecursionlimit(1000000)

try:
    from . import config
except ImportError:
    import config
RUN = config.DATA            # kept for compatibility; reconciliations live under config.RECONCILIATIONS
IQ = os.path.dirname(config.SPECIES_TREE)
ENV = config.BIN
SCRATCH = config.TABLES

_TAG = re.compile(r"[:\[]([SDH])=([^:\]]+)")


def parse_tree(nwk):
    """Newick/NHX/jplace parser -> dict of lists: ch, lab, par, bl, tags, edge_num."""
    ch, lab, par, bl, tags, en = [[]], [None], [-1], [0.0], [{}], [None]

    def new(parent):
        ch.append([]); lab.append(None); par.append(parent); bl.append(0.0); tags.append({}); en.append(None)
        v = len(ch) - 1
        ch[parent].append(v)
        return v

    stack, cur, i, n = [], 0, 0, len(nwk)
    while i < n:
        c = nwk[i]
        if c == "(":
            v = new(cur); stack.append(cur); cur = v; i += 1
        elif c == ",":
            cur = new(stack[-1]); i += 1
        elif c == ")":
            cur = stack.pop(); i += 1
        elif c == ";":
            break
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < n and nwk[j] not in ",():;[{":
                j += 1
            if j > i:
                lab[cur] = nwk[i:j].strip("'")
            while j < n and nwk[j] in ":[{":
                if nwk[j] == ":":
                    k = j + 1
                    while k < n and nwk[k] not in ",();[{":
                        k += 1
                    bl[cur] = float(nwk[j + 1:k])
                    j = k
                elif nwk[j] == "[":
                    k = nwk.index("]", j)
                    for key, val in _TAG.findall(nwk[j:k + 1]):
                        tags[cur][key] = val
                    j = k + 1
                else:  # jplace edge number
                    k = nwk.index("}", j)
                    en[cur] = int(nwk[j + 1:k])
                    j = k + 1
            i = j
    # the parser's node 0 is a container whose single child is the real root when the
    # string starts with "(" -> collapse it
    if len(ch[0]) == 1 and lab[0] is None:
        root = ch[0][0]
        par[root] = -1
        ch[0] = []
    else:
        root = 0
    return dict(ch=ch, lab=lab, par=par, bl=bl, tags=tags, en=en, root=root)


def postorder(t, root=None):
    root = t["root"] if root is None else root
    out, st = [], [(root, False)]
    while st:
        v, done = st.pop()
        if done:
            out.append(v)
        else:
            st.append((v, True))
            for c in t["ch"][v]:
                st.append((c, False))
    return out


class SpeciesTree:
    def __init__(self):
        t = parse_tree(open(config.SPECIES_TREE).read().strip())
        self.t = t
        ch, par, bl, lab = t["ch"], t["par"], t["bl"], t["lab"]
        self.root = t["root"]
        self.ch, self.par, self.bl, self.lab = ch, par, bl, lab
        n = len(ch)
        order = [self.root]
        for v in order:
            order.extend(ch[v])
        self.depth = [0] * n
        self.dr = [0.0] * n
        for v in order:
            if par[v] >= 0:
                self.depth[v] = self.depth[par[v]] + 1
                self.dr[v] = self.dr[par[v]] + bl[v]
        self.leaf_of = {lab[v]: v for v in range(n) if not ch[v] and lab[v]}
        # clades
        below = [None] * n
        for v in postorder(t):
            below[v] = frozenset([lab[v]]) if not ch[v] else frozenset().union(*(below[c] for c in ch[v]))
        self.below = below
        self.all = below[self.root]
        self.node_of_clade = {below[v]: v for v in range(n)}
        # LCA (binary lifting)
        self.LOG = max(1, (n - 1).bit_length())
        up0 = [p if p >= 0 else self.root for p in par]
        self.up = [up0]
        for _ in range(self.LOG):
            prev = self.up[-1]
            self.up.append([prev[prev[v]] for v in range(n)])
        # RED
        self.red = [None] * n
        lab_to_node = {lab[v]: v for v in range(n) if lab[v]}
        for line in open(config.SPECIES_RED):
            f = line.rstrip("\n").split("\t")
            if f[0] in lab_to_node and f[2] != "RED":
                self.red[lab_to_node[f[0]]] = float(f[2])
        self.red[self.root] = 0.0 if self.red[self.root] is None else self.red[self.root]
        # a few unlabelled internal nodes are absent from the RED table: fill them with the
        # standard RED rule, RED(p) + (1 - RED(p)) * a / (a + b), b = mean distance to tips
        sum_tip = [0.0] * n
        n_tip = [0] * n
        for v in postorder(t):
            if not ch[v]:
                n_tip[v] = 1
            else:
                for c in ch[v]:
                    n_tip[v] += n_tip[c]
                    sum_tip[v] += sum_tip[c] + n_tip[c] * bl[c]
        for v in order:
            if self.red[v] is None and par[v] >= 0:
                if not ch[v]:
                    self.red[v] = 1.0
                else:
                    rp, a, b = self.red[par[v]], bl[v], sum_tip[v] / n_tip[v]
                    self.red[v] = rp + (1 - rp) * (a / (a + b) if a + b > 0 else 0.0)

    def lca(self, a, b):
        d, up = self.depth, self.up
        if d[a] < d[b]:
            a, b = b, a
        diff = d[a] - d[b]
        k = 0
        while diff:
            if diff & 1:
                a = up[k][a]
            diff >>= 1; k += 1
        if a == b:
            return a
        for k in range(self.LOG, -1, -1):
            if up[k][a] != up[k][b]:
                a, b = up[k][a], up[k][b]
        return up[0][a]

    # ---- points ----
    def point_depth(self, p):
        u, h = p
        return self.dr[u] - h

    def point_dist(self, p, q):
        (u, h), (v, k) = p, q
        if u == v:
            return abs(h - k)
        w = self.lca(u, v)
        da, db = self.point_depth(p), self.point_depth(q)
        if w == u:
            return db - da
        if w == v:
            return da - db
        return (da - self.dr[w]) + (db - self.dr[w])

    def point_red(self, p):
        u, h = p
        pu = self.par[u]
        if pu < 0 or self.bl[u] <= 0:
            return self.red[u]
        ru, rp = self.red[u], self.red[pu]
        if ru is None or rp is None:
            return None
        return ru - (ru - rp) * min(max(h / self.bl[u], 0.0), 1.0)

    # ---- routes: lists of segments (u, h_start, h_end) ----
    def path(self, a, b):
        w = self.lca(a, b)
        segs = []
        x = a
        while x != w:
            segs.append((x, 0.0, self.bl[x])); x = self.par[x]
        down = []
        y = b
        while y != w:
            down.append((y, self.bl[y], 0.0)); y = self.par[y]
        return segs + down[::-1]


def route_len(route):
    return sum(abs(h1 - h0) for _, h0, h1 in route)


def reverse_route(route):
    return [(u, h1, h0) for u, h0, h1 in reversed(route)]


def point_on_route(route, s):
    """Point at distance s from the start of the route (clamped to the ends)."""
    if not route:
        return None
    for u, h0, h1 in route:
        L = abs(h1 - h0)
        if s <= L or (u, h0, h1) == route[-1]:
            if L <= 0:
                return (u, h0)
            f = min(max(s / L, 0.0), 1.0)
            return (u, h0 + (h1 - h0) * f)
        s -= L


class RecSpeciesMap:
    """Maps reconciliation species labels (SpeciesRax-rooted tree) onto IQ-TREE coordinates.
    The two trees share the unrooted topology but are rooted differently."""

    def __init__(self, sp):
        self.sp = sp
        t = parse_tree(open(os.path.join(config.DATA, "species_tree", "inferred_species_tree.newick")).read().strip())
        below = [None] * len(t["ch"])
        for v in postorder(t):
            below[v] = frozenset([t["lab"][v]]) if not t["ch"][v] else frozenset().union(*(below[c] for c in t["ch"][v]))
        self.clade = {t["lab"][v]: below[v] for v in range(len(t["ch"])) if t["lab"][v]}
        self.info = {}
        for name, C in self.clade.items():
            if C in sp.node_of_clade:
                u = sp.node_of_clade[C]
                self.info[name] = ("node", u)
            elif C == sp.all:
                self.info[name] = ("node", sp.root)
            else:
                D = sp.node_of_clade.get(sp.all - C)
                self.info[name] = ("above", D)  # C is the complement of IQ clade D

    def point(self, name):
        kind, u = self.info[name]
        return u if kind == "node" else self.sp.par[u]

    def extension(self, name, frac=0.5):
        """Segment leaving clade `name` along the edge that separates it from the rest."""
        kind, u = self.info[name]
        sp = self.sp
        if kind == "node":
            if sp.par[u] < 0:
                return []
            return [(u, 0.0, frac * sp.bl[u])]
        return [(u, sp.bl[u], (1 - frac) * sp.bl[u])]

    def inside(self, a, b):
        """clade(a) is within clade(b) in the reconciliation rooting."""
        return self.clade[a] <= self.clade[b]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name = line[1:].split()[0]; buf = []
        elif name is not None:
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def partition_models():
    """family -> (alpha, speed) from IQ-TREE's .iqtree report.

    Edge-proportional (-p) model: the partition's branch lengths are speed x species-tree
    lengths. (The {x} after each partition in best_model.nex is that partition's total
    tree length, not its speed.)"""
    lines = open(config.IQTREE_REPORT).read().split("\n")
    names = {}
    i = next(k for k, l in enumerate(lines) if l.strip().startswith("ID") and "Name" in l)
    for l in lines[i + 1:]:
        f = l.split()
        if len(f) < 3 or not f[0].isdigit():
            break
        names[f[0]] = f[-1]
    i = next(k for k, l in enumerate(lines) if l.strip().startswith("ID") and "Speed" in l)
    out = {}
    for l in lines[i + 1:]:
        f = l.split()
        if len(f) < 4 or not f[0].isdigit():
            break
        alpha = float(re.search(r"\{([0-9.eE+-]+)\}", f[3]).group(1))
        out[names[f[0]][1:]] = (alpha, float(f[2]))
    return out
