#!/usr/bin/env python3

###############################################################################
#
#    Copyright (C) 2023 Ben Woodcroft
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
###############################################################################

__author__ = "Ben Woodcroft"
__copyright__ = "Copyright 2023"
__credits__ = ["Ben Woodcroft"]
__license__ = "GPL3"
__maintainer__ = "Ben Woodcroft"
__email__ = "benjwoodcroft near gmail.com"
__status__ = "Development"

import argparse
import logging
import sys
import os
import polars as pl
import dendropy

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    parent_parser.add_argument('--taxonomy', help='2 column <ID><tab><taxonomy> with 7 level taxonomy', required=True)
    parent_parser.add_argument('--tree', help='tree', required=True)
    parent_parser.add_argument('--outgroup-taxon', help='outgroup taxon', required=True)
    parent_parser.add_argument('--output-tree', help='output tree', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read taxonomies, keeping a list of those that include the target taxon
    rerooting_leaves = []
    taxonomies = pl.read_csv(args.taxonomy, separator='\t', has_header=False)
    taxonomies.columns = ['id','taxonomy']
    for row in taxonomies.rows(named=True):
        id = row['id'].split('.')[0].replace('_','')
        tax = row['taxonomy']
        tax = list([s.strip() for s in tax.split(';')])
        if len(tax) != 7:
            raise Exception("Unexpected taxon format: %s" % row['taxonomy'])
        if args.outgroup_taxon in tax:
            rerooting_leaves.append(id)
    logging.info("Found %d entries in the taxonomy file to reroot from" % len(rerooting_leaves))

    # Read the tree
    tree = dendropy.Tree.get(path=args.tree, schema="newick")

    leaf_names = [l.taxon.label for l in tree.leaf_nodes() if l.taxon.label in rerooting_leaves]
    logging.info("Found %d entries in the tree to reroot from" % len(leaf_names))
    if len(leaf_names) == 0:
        raise Exception("No leaves found in the tree to reroot from, did you specify a good taxon?")

    # Get MRCA of all rerooting leaves
    mrca = tree.mrca(taxon_labels=leaf_names)

    # Check that the MRCA is not the root, otherwise croak - deal with this later
    if mrca == tree.seed_node:
        raise Exception("MRCA is the root, cannot reroot without more coding effort")

    # Root the tree at the MRCA
    tree.reroot_at_edge(mrca.edge, update_bipartitions=False)

    # Write the tree
    tree.write(path=args.output_tree, schema="newick")
    logging.info("Wrote tree to %s" % args.output_tree)
