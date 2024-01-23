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
import re
import polars as pl
import dendropy

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    parent_parser.add_argument('--gold-standard-taxonomy', help='2 column <ID><tab><taxonomy> with 7 level taxonomy', required=True)
    # parent_parser.add_argument('--observed-taxonomy', help='e.g. consensus from tax2tree', required=True)
    # tree
    parent_parser.add_argument('--observed-tree', help='tree in newick format', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # For each taxonomy, get the MRCA by taking the tax2tree annotation.
    tree1 = dendropy.Tree.get(path=args.observed_tree, schema="newick")
    name_to_node = {}
    support_removal = re.compile(r'.*:')
    for node in tree1.preorder_node_iter():
        if node.label is not None:
            name = support_removal.sub('', node.label)
            if not node.is_leaf():
                name_to_node[name] = node
    logging.info("Read in tree with %d named internal nodes" % len(name_to_node))

    # Read the taxonomy, making a map of level to taxon to leaf name
    level_to_taxon_to_leaf = [{} for i in range(7)]
    taxonomies = pl.read_csv(args.gold_standard_taxonomy, separator='\t', has_header=False)
    taxonomies.columns = ['id','taxonomy']

    for row in taxonomies.rows(named=True):
        id = row['id']
        tax = row['taxonomy']
        taxons = [t.strip() for t in tax.split(';')]
        if len(taxons) != 7:
            raise Exception("Unexpected taxon format: %s" % row['taxonomy'])
        for i in range(7):
            taxon = taxons[i]
            if taxon not in level_to_taxon_to_leaf[i]:
                level_to_taxon_to_leaf[i][taxon] = []
            level_to_taxon_to_leaf[i][taxon].append(id)

    # How many taxons of each level are monophyletic in the tree?
    logging.warning("This code still needs to be debugged, but kinda close")
    for i in range(7):
        level = i+1
        taxon_to_leaf = level_to_taxon_to_leaf[i]
        logging.debug("Level %d has %d taxons" % (level, len(taxon_to_leaf)))

        for name, leaves in taxon_to_leaf.items():
            # get named node
            if 'c__Caudoviricetes' in name:
                import IPython; IPython.embed()

            if name != 'c__Caudoviricetes': continue #debug

            try:
                node = name_to_node[name]
            except KeyError:
                logging.warning("Taxon %s not found in tree" % name)
                continue

            # get all leaves under node
            node_leaves = [leaf.label for leaf in node.leaf_iter()]
            correct_leaf_count = len([l for l in node_leaves if l in leaves])
            incorrect_leaf_count = len([l for l in node_leaves if l not in leaves])

            print('\t'.join([
                str(level),
                name,
                str(len(leaves)),
                str(correct_leaf_count),
                str(incorrect_leaf_count),
            ]))

        


    # Now read the tree, and for each node, check if it is monophyletic
    # for each level


