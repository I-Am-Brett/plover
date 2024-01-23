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

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    parent_parser.add_argument('--taxonomy', help='2 column <ID><tab><taxonomy> with 7 level taxonomy', required=True)
    # level
    parent_parser.add_argument('--level', help='dereplication level (1 letter)', required=True)
    parent_parser.add_argument('--num-per-level', help='choose this many reps for each dereplication level', required=True, default=1, type=int)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    taxonomies = pl.read_csv(args.taxonomy, separator='\t', has_header=False)
    taxonomies.columns = ['id','taxonomy']

    # Choose 1 representative per family
    levels = ['k__','p__','c__','o__','f__','g__','s__']
    dereplication_index = levels.index(args.level+'__')

    taxonomies = taxonomies.with_columns(
        pl.col('taxonomy').str.split(';').list.get(dereplication_index).alias('dereplication_taxon')
    )
    derep = taxonomies.groupby('dereplication_taxon').head(args.num_per_level)

    # Print the dereplicated entries
    derep.select(['id','taxonomy']).write_csv('/dev/stdout', separator='\t', has_header=False)
