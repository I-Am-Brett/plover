"""
compute_red.py — Compute Relative Evolutionary Divergence (RED) for all nodes in a rooted tree.

Definition (Parks et al., 2018; see also castor::get_reds):
For a node n with parent p:
  RED(n) = P + (a / (a + b)) * (1 - P)
where
  P = RED(p)
  a = branch length from p -> n
  b = average distance from n to all descendant tips (i.e., mean path length within n's subtree)

Notes:
- Requires a rooted tree with branch lengths.
- Tips will end up with RED = 1 by definition (b = 0).
- Internal nodes have 0 < RED < 1.

Outputs:
1) <out_prefix>.tsv       — per-node table with RED and metadata
2) <out_prefix>.red.nwk   — Newick with **branch lengths = RED deltas** (child_RED - parent_RED)

Usage:
  python compute_red.py --tree input.nwk --output mytree
"""
import argparse
from typing import Tuple, Dict
from Bio import Phylo

def is_leaf(clade) -> bool:
    return len(getattr(clade, "clades", [])) == 0

def postorder(clade):
    for child in clade.clades:
        yield from postorder(child)
    yield clade

def preorder(clade):
    yield clade
    for child in clade.clades:
        yield from preorder(child)

def compute_subtree_tip_stats(root) -> Tuple[Dict[int,int], Dict[int,float]]:
    """
    For each node (by id), compute:
      tip_count[node] = number of descendant tips (including itself if tip)
      sum_to_tips[node] = sum of distances from this node to each descendant tip
    For a tip, tip_count=1 and sum_to_tips=0.
    For an internal node u with children v:
      tip_count[u] = sum(tip_count[v])
      sum_to_tips[u] = sum( sum_to_tips[v] + tip_count[v] * branch_length(u->v) )
    """
    tip_count: Dict[int,int] = {}
    sum_to_tips: Dict[int,float] = {}

    for clade in postorder(root):
        node_id = id(clade)
        if is_leaf(clade):
            tip_count[node_id] = 1
            sum_to_tips[node_id] = 0.0
        else:
            total_tips = 0
            total_sum = 0.0
            for child in clade.clades:
                bl = child.branch_length if child.branch_length is not None else 0.0
                child_id = id(child)
                total_tips += tip_count[child_id]
                total_sum += sum_to_tips[child_id] + tip_count[child_id] * bl
            tip_count[node_id] = total_tips
            sum_to_tips[node_id] = total_sum
    return tip_count, sum_to_tips

def assign_reds(root):
    """
    Compute RED for all nodes using preorder traversal starting at RED(root) = 0.
    For a child n of parent p:
        RED(n) = P + (a / (a + b)) * (1 - P)
      where a is branch_length(p->n), and
            b is average distance from n to its descendant tips.
    Returns (reds, avg_to_tips, tip_count)
    """
    tip_count, sum_to_tips = compute_subtree_tip_stats(root)

    # Precompute average distance b for each node n
    avg_to_tips: Dict[int, float] = {}
    for clade in preorder(root):
        nid = id(clade)
        c = tip_count[nid]
        s = sum_to_tips[nid]
        avg_to_tips[nid] = (s / c) if c > 0 else 0.0

    reds: Dict[int, float] = {}
    reds[id(root)] = 0.0

    # Traverse preorder and assign RED to children
    for parent in preorder(root):
        P = reds[id(parent)]
        for child in parent.clades:
            a = child.branch_length if child.branch_length is not None else 0.0
            b = avg_to_tips[id(child)]
            denom = a + b
            if denom > 0.0:
                child_red = P + (a / denom) * (1.0 - P)
            else:
                child_red = P
            reds[id(child)] = child_red
    return reds, avg_to_tips, tip_count

def main():
    ap = argparse.ArgumentParser(description="Compute Relative Evolutionary Divergence (RED) on a rooted, branch-length tree.")
    ap.add_argument("--tree", required=True, help="Input rooted Newick/Nexus tree with branch lengths")
    ap.add_argument("--output", required=True, help="Output prefix (e.g., results/mytree)")
    ap.add_argument("--format", default=None, choices=[None, "newick", "nexus", "phyloxml"],
                    help="Force input format (auto-detected by extension if omitted)")
    args = ap.parse_args()

    # If format is not provided, assume newick to match common usage
    tree = Phylo.read(args.tree, args.format if args.format else "newick")

    if not getattr(tree, "rooted", True):
        print("WARNING: Tree is not marked as rooted; continuing, but RED requires a rooted tree.")

    root = tree.root
    reds, avg_to_tips, tip_count = assign_reds(root)

    # Build parent map for convenience
    parent_map = {}
    for parent in preorder(root):
        for child in parent.clades:
            parent_map[id(child)] = parent

    # Prepare table rows and annotate comments
    rows = []
    internal_counter = 0
    name_cache: Dict[int, str] = {}

    def node_name(clade):
        nid = id(clade)
        if nid in name_cache:
            return name_cache[nid]
        if clade.name:
            name_cache[nid] = clade.name
            return clade.name
        if is_leaf(clade):
            # leaves should generally be named; keep empty if not
            name_cache[nid] = ""
            return ""
        nonlocal internal_counter
        internal_counter += 1
        synth = f"NODE_{internal_counter}"
        name_cache[nid] = synth
        return synth

    # Fill rows
    for clade in preorder(root):
        nid = id(clade)
        is_tip = int(is_leaf(clade))
        name = node_name(clade)
        red = reds[nid]
        parent = parent_map.get(nid, None)
        parent_name = node_name(parent) if parent is not None else ""
        a = clade.branch_length if parent is not None and clade.branch_length is not None else 0.0
        b = 0.0  # will recompute below
        # compute avg distance to tips for this node
        # This mirrors what we had in assign_reds
        # avg_to_tips already holds it:
        b = avg_to_tips[nid]
        rows.append((name, is_tip, f"{red:.10f}", parent_name, f"{a:.10f}", f"{b:.10f}", tip_count[nid]))
        clade.comment = f"RED={red:.6f}"

    # Write TSV
    tsv_path = f"{args.output}.tsv"
    with open(tsv_path, "w") as f:
        f.write("node\tis_tip\tRED\tparent\ta(parent_to_node)\tb(avg_node_to_tips)\ttip_count\n")
        for row in rows:
            f.write("\t".join(map(str, row)) + "\n")

    # Now override branch lengths in the exported tree to be RED deltas:
    # For each edge p->n, set length = reds[n] - reds[p]  (root has no incoming edge)
    for parent in preorder(root):
        P = reds[id(parent)]
        for child in parent.clades:
            child_red = reds[id(child)]
            delta = child_red - P
            # Numerical safety: clamp tiny negatives due to float error
            if delta < 0 and abs(delta) < 1e-12:
                delta = 0.0
            child.branch_length = float(delta)

    # Write Newick with delta RED edge lengths
    newick_path = f"{args.output}.red.nwk"
    Phylo.write(tree, newick_path, "newick")

    print(f"Wrote: {tsv_path}")
    print(f"Wrote: {newick_path}")

if __name__ == "__main__":
    main()