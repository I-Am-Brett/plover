#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SpeciesRax-style species-branch length estimation from NHX gene trees.

- Strict f-relevant paths:
    start at ES mapped to parent e,
    end at ES mapped to child f,
    and the segment can't "leave" {e,f} via ES/ET in between. ED is fine.
- Aggregates path lengths across genes with optional weights w(G).
- Writes TSV to stdout and a species Newick with child-edge lengths = t̂(f).
- Sets branches with no estimate to 0.0 (SpeciesRax-style).

CLI:
  --species S.nwk          species tree (Newick; internal nodes named like s13)
  --genes genes.txt        text file with paths to NHX gene trees (one per line)
  --out-newick out.nwk     write species tree with estimated lengths
  --use_nhx_B              prefer NHX B= for gene edge lengths (if present)
  --weights weights.tsv    TSV: gene_path <TAB> wG  (default wG=1)

Notes:
  - If you want to clamp very tiny estimates to 0, set EPS > 0 below.
"""

from __future__ import annotations
import argparse
import sys
from typing import List, Dict, Tuple, Optional

# ---------- tqdm (progress) ----------
try:
    from tqdm import tqdm as _tqdm
    def tqdm(iterable, **kw): return _tqdm(iterable, **kw)
except Exception:
    def tqdm(iterable, **kw): return iterable

# ---------- config ----------
EPS = 0.0  # set to e.g. 1e-12 to clamp tiny t̂(f) to zero

# ---------- minimal Newick (+NHX) ----------
class Node:
    __slots__ = ("name", "length", "children", "parent", "attrs")
    def __init__(self):
        self.name: str = ""
        self.length: Optional[float] = None   # edge length to parent
        self.children: List["Node"] = []
        self.parent: Optional["Node"] = None
        self.attrs: Dict[str, str] = {}       # NHX key->value

    def is_leaf(self) -> bool:
        return not self.children

def parse_newick(s: str) -> Node:
    i, n = 0, len(s)

    def skip_ws(j: int) -> int:
        while j < n and s[j].isspace():
            j += 1
        return j

    def parse_label(j: int) -> Tuple[str, int]:
        j0 = j
        while j < n and s[j] not in "(),:[];":
            j += 1
        return s[j0:j].strip(), j

    def parse_number(j: int) -> Tuple[Optional[float], int]:
        j0 = j
        while j < n and s[j] not in "(),:[];":
            j += 1
        txt = s[j0:j].strip()
        if not txt:
            return None, j
        try:
            return float(txt), j
        except:
            return None, j

    def parse_nhx(j: int, node: Node) -> int:
        if j < n and s[j] == '[' and s[j+1:j+7] == "&&NHX:":
            k = j + 7
            buf = []
            while k < n and s[k] != ']':
                buf.append(s[k]); k += 1
            for part in "".join(buf).split(':'):
                if '=' in part:
                    K, V = part.split('=', 1)
                    node.attrs[K] = V
            if k < n and s[k] == ']':
                k += 1
            return k
        return j

    def parse_subtree(j: int) -> Tuple[Node, int]:
        j = skip_ws(j)
        node = Node()
        if j < n and s[j] == '(':
            j += 1
            while True:
                child, j = parse_subtree(j)
                child.parent = node
                node.children.append(child)
                j = skip_ws(j)
                if j < n and s[j] == ',':
                    j += 1; continue
                elif j < n and s[j] == ')':
                    j += 1; break
                else:
                    raise ValueError(f"Malformed Newick at pos {j}")
            j = skip_ws(j)
            if j < n and s[j] not in "(),:[];":
                node.name, j = parse_label(j)
        else:
            node.name, j = parse_label(j)

        j = skip_ws(j)
        if j < n and s[j] == ':':
            j += 1
            node.length, j = parse_number(j)
            j = skip_ws(j)
        if j < n and s[j] == '[':
            j = parse_nhx(j, node)
            j = skip_ws(j)
        return node, j

    root, i = parse_subtree(i)
    i = skip_ws(i)
    if i < n and s[i] == ';':
        i += 1
    root.length = None
    return root

def write_newick(root: Node) -> str:
    def rec(u: Node) -> str:
        if u.children:
            kids = ",".join(rec(c) for c in u.children)
            label = u.name or ""
            here = f"({kids}){label}"
        else:
            here = u.name or ""
        if u.parent is not None:
            bl = "" if u.length is None else f":{u.length:.10g}"
            return here + bl
        return here
    return rec(root) + ";"

# ---------- species helpers ----------
def species_parent_map(species_root: Node) -> Tuple[Dict[str, str], Dict[str, Node]]:
    by = {}
    parent = {}
    def dfs(u: Node):
        if not u.name:
            raise ValueError("Species tree nodes must be named (e.g., s13).")
        by[u.name] = u
        for v in u.children:
            parent[v.name] = u.name
            dfs(v)
    dfs(species_root)
    return parent, by

# ---------- reconciliation semantics ----------
def nhx_sigma(node: Node) -> str:
    H = node.attrs.get('H', 'N')
    if H and H.startswith('Y'):
        return 'ET'
    D = node.attrs.get('D', 'N')
    if D == 'Y':
        return 'ED'
    return 'ES'

def nhx_species(node: Node) -> Optional[str]:
    return node.attrs.get('S')

# ---------- strict f-relevant paths ----------
def collect_relevant_paths_for_branch_strict(root: Node, e: str, f: str) -> List[float]:
    """
    Strict-ish SpeciesRax-style:
      - start at ES mapped to e (ancestor),
      - end at ES mapped to f (descendant),
      - no ES mapped outside {e,f} in between,
      - ED allowed inside,
      - ET allowed only if its S= stays within {e,f}; else path is invalid.
    Returns list of lengths (sum of edge lengths) for all valid paths in this gene.
    """
    paths: List[float] = []

    def edge_len(u: Node) -> float:
        return float(u.length) if u.length is not None else 0.0

    # cumulative root->node length
    cum: Dict[Node, float] = {}
    def pre(u: Node, acc: float):
        cum[u] = acc
        for v in u.children:
            pre(v, acc + edge_len(v))
    pre(root, 0.0)

    def dfs(u: Node, last_e_es: Optional[Node], valid: bool):
        sig = nhx_sigma(u)   # ES / ED / ET
        sp  = nhx_species(u) # can be None

        if last_e_es is not None:
            # We're inside a candidate path segment
            if sig == 'ES':
                if sp not in (e, f):
                    last_e_es = None
                    valid = False
                elif sp == f and valid:
                    # close one path
                    paths.append(cum[u] - cum[last_e_es])
                    # allow nested paths (use the ES(f) as new anchor)
                    last_e_es = u
            elif sig == 'ET':
                if sp not in (e, f):
                    last_e_es = None
                    valid = False
            else:
                # ED: allowed, keep going
                pass

        # If not on a candidate, only ES(e) can start one
        if last_e_es is None and sig == 'ES' and sp == e:
            last_e_es = u
            valid = True

        for v in u.children:
            dfs(v, last_e_es, valid)

    dfs(root, None, True)
    return paths

# ---------- weights ----------
def load_weights(path: Optional[str]) -> Dict[str, float]:
    if not path:
        return {}
    w = {}
    with open(path, 'r') as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 2: continue
            w[parts[0]] = float(parts[1])
    return w

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--species', required=True, help='Species tree Newick (internal nodes named)')
    ap.add_argument('--genes', required=True, help='Text file: one NHX gene-tree path per line')
    ap.add_argument('--out-newick', required=True, help='Output species Newick with estimated lengths')
    ap.add_argument('--use_nhx_B', action='store_true', help='Use NHX B= for gene edge lengths')
    ap.add_argument('--weights', default=None, help='Optional TSV: gene_path  wG')
    args = ap.parse_args()

    # load species
    with open(args.species, 'r') as fh:
        species_root = parse_newick(fh.read())
    parent_of, species_by = species_parent_map(species_root)
    branches: List[Tuple[str, str]] = [(p, c) for c, p in parent_of.items()]

    # weights
    weights = load_weights(args.weights)

    # accumulators per species branch
    agg: Dict[Tuple[str, str], Tuple[int, float, float]] = {b: (0, 0.0, 0.0) for b in branches}

    # read gene paths
    with open(args.genes, 'r') as lst:
        gene_paths = [ln.strip() for ln in lst if ln.strip()]

    for gpath in tqdm(gene_paths, desc="Processing gene trees"):
        with open(gpath, 'r') as fh:
            gene_root = parse_newick(fh.read())

        if args.use_nhx_B:
            def patch(u: Node):
                if u.length is not None:
                    b = u.attrs.get('B')
                    if b is not None:
                        try:
                            u.length = float(b)
                        except:
                            pass
                for v in u.children:
                    patch(v)
            patch(gene_root)

        wG = weights.get(gpath, 1.0)

        for e, f in branches:
            lens = collect_relevant_paths_for_branch_strict(gene_root, e, f)
            if not lens:
                continue
            n0, sw, swt = agg[(e, f)]
            n0 += len(lens)
            sw += wG * len(lens)
            swt += wG * sum(lens)
            agg[(e, f)] = (n0, sw, swt)

    # TSV to stdout + gather t̂
    print("species_child\tspecies_parent\tn_paths\tsum_w\tsum_w_t\tt_hat")
    t_hat_by_child: Dict[str, float] = {}
    for e, f in sorted(agg.keys()):
        n_paths, sw, swt = agg[(e, f)]
        t_hat = (swt / sw) if sw > 0 else float('nan')
        t_hat_by_child[f] = t_hat
        print(f"{f}\t{e}\t{n_paths}\t{sw:.6g}\t{swt:.6g}\t{(0.0 if (t_hat!=t_hat) else t_hat):.6g}")

    # export species newick with t̂(f) as child-edge; 0.0 when missing or tiny
    def set_lengths(u: Node):
        for v in u.children:
            est = t_hat_by_child.get(v.name)
            if est is None or (est != est) or (EPS > 0.0 and est < EPS):
                v.length = 0.0
            else:
                v.length = est
            set_lengths(v)
    set_lengths(species_root)

    with open(args.out_newick, 'w') as fo:
        fo.write(write_newick(species_root))

if __name__ == "__main__":
    main()
