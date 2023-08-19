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
    parent_parser.add_argument('--tree', help='tree', required=True, type=int)
    parent_parser.add_argument('--outgroup-taxon', help='outgroup taxon', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # How many taxons of each level are monophyletic in the tree?

    # First read the taxonomy, making a map of level to taxon to leaf name
    level_to_taxon_to_leaf = [{} for i in range(7)]
    taxonomies = pl.read_csv(args.taxonomy, separator='\t', has_header=False)
    taxonomies.columns = ['id','taxonomy']

    for row in taxonomies.rows(named=True):
        id = row['id']
        tax = row['taxonomy']
        if len(taxons) != 7:
            raise Exception("Unexpected taxon format: %s" % row['taxonomy'])
        for i in range(7):
            taxon = taxons[i]
            if taxon not in level_to_taxon_to_leaf[i]:
                level_to_taxon_to_leaf[i][taxon] = []
            level_to_taxon_to_leaf[i][taxon].append(id)

    # Now read the tree, and for each node, check if it is monophyletic
    # for each level
    tree1 = dendropy.Tree.get(path=args.tree, schema="newick")
    raise NotImplementedError("TODO: implement this")
    for node in tree1.leaves():
        name = node.taxon.label

