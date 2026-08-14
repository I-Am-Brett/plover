#!/usr/bin/env python3
"""Arbitrarily resolve polytomies in gene trees, rewriting them in place.

SpeciesRax needs binary gene trees. Tree inference leaves multifurcations wherever it
could not resolve a relationship, so those get split arbitrarily into a series of
zero-length branches.

Replaces an earlier R implementation that used ape's multi2di. Two details of ape's
behaviour are preserved deliberately:

* An unrooted tree is written with a trifurcating root, and ape's is.binary() counts that
  as binary. So a root with exactly three children is left alone; only a root with four or
  more is resolved. Splitting a trifurcating root would silently turn an unrooted tree into
  a rooted one.
* Files are only rewritten when something actually changed, so untouched trees keep their
  original formatting and mtime.

Trees are read and written with ete3's format 1, which treats internal node labels as
opaque strings. IQ-TREE run with both -alrt and -B labels internal nodes with a combined
"SH-aLRT/UFboot" value such as `78.1/78`, which is not a number, so format 0 (which parses
labels as float support values) rejects the file outright. ape read those labels as
strings, and format 1 does the same.
"""

import argparse
import logging
import os
import sys

from ete3 import Tree
from tqdm import tqdm


# ete3 newick format 1: internal node labels are read and written as opaque strings rather
# than parsed as numeric support values.
NEWICK_FORMAT = 1


def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s %(levelname)s: %(message)s',
        datefmt='%Y/%m/%d %I:%M:%S %p',
    )


def find_tree_files(root, suffix):
    """Every file under root ending in suffix, recursively."""
    found = []
    for dirpath, _dirnames, filenames in os.walk(root):
        for filename in filenames:
            if filename.endswith(suffix):
                found.append(os.path.join(dirpath, filename))
    found.sort()
    return found


def resolve_tree(tree):
    """Arbitrarily resolve every polytomy. Returns True if the tree was changed."""
    # Collect first: resolving a node inserts new nodes, so mutating mid-traversal is not
    # safe.
    polytomies = []
    for node in tree.traverse('postorder'):
        # The root of an unrooted tree legitimately has three children.
        limit = 3 if node.is_root() else 2
        if len(node.children) > limit:
            polytomies.append(node)

    for node in polytomies:
        node.resolve_polytomy(default_dist=0.0, default_support=0.0, recursive=False)

    return bool(polytomies)


def process(path):
    """Resolve one tree file in place. Returns True if it was rewritten."""
    tree = Tree(path, format=NEWICK_FORMAT)
    if not resolve_tree(tree):
        return False
    # dist_formatter matches the 10 decimal places IQ-TREE writes; ete3 otherwise rounds
    # branch lengths to 6 significant figures. format_root_node=False keeps ete3 from
    # appending a branch length to the root, which no tree here has.
    tree.write(
        outfile=path,
        format=NEWICK_FORMAT,
        format_root_node=False,
        dist_formatter='%0.10f',
    )
    return True


def main():
    parser = argparse.ArgumentParser(
        description='Arbitrarily resolve polytomies in gene trees, in place.'
    )
    parser.add_argument(
        '--tree-files',
        required=True,
        help='Directory to search recursively for tree files, or a single tree file when '
             '--just-one is given.',
    )
    parser.add_argument(
        '--just-one',
        '--justOne',
        dest='just_one',
        action='store_true',
        help='Treat --tree-files as a single tree file rather than a directory.',
    )
    parser.add_argument(
        '--suffix',
        default='.treefile',
        help='Filename suffix to search for (default: .treefile).',
    )
    args = parser.parse_args()

    setup_logging()

    if args.just_one:
        trees = [args.tree_files]
    else:
        if not os.path.isdir(args.tree_files):
            logging.error(f'Not a directory: {args.tree_files}')
            sys.exit(1)
        trees = find_tree_files(args.tree_files, args.suffix)

    logging.info(f'Found {len(trees)} tree file(s) to check')

    changed = 0
    failed = 0
    for path in tqdm(trees, desc='Resolving polytomies'):
        try:
            if process(path):
                changed += 1
        except Exception as exception:
            # One malformed tree should not lose the whole run's work.
            failed += 1
            logging.error(f'Could not process {path}: {exception}')

    logging.info(f'Resolved polytomies in {changed} of {len(trees)} tree(s)')
    if failed:
        logging.error(f'{failed} tree(s) could not be processed')
        sys.exit(1)


if __name__ == '__main__':
    main()
