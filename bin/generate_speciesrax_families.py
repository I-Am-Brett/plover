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

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

# Stolen from https://github.com/lh3/readfq/blob/master/readfq.py
def readfq(fp): # this is a generator function
    last = None # this is a buffer keeping the last unprocessed line
    while True: # mimic closure; is it a bad idea?
        if not last: # the first record or a record following a fastq
            for l in fp: # search for the start of the next record
                if l[0] in '>@': # fasta/q header line
                    last = l[:-1] # save this line
                    break
        if not last: break
        name, seqs, last = last[1:].partition(" ")[0], [], None
        for l in fp: # read the sequence
            if l[0] in '@+>':
                last = l[:-1]
                break
            seqs.append(l[:-1])
        if not last or last[0] != '+': # this is a fasta record
            yield name, ''.join(seqs), None # yield a fasta record
            if not last: break
        else: # this is a fastq record
            seq, leng, seqs = ''.join(seqs), 0, []
            for l in fp: # read the quality
                seqs.append(l[:-1])
                leng += len(l) - 1
                if leng >= len(seq): # have read enough quality
                    last = None
                    yield name, seq, ''.join(seqs); # yield a fastq record
                    break
            if last: # reach EOF before reading enough quality
                yield name, seq, None # yield a fasta record instead
                break

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    # --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} --mapping-files-directory {params.mapping_files_directory}
    parent_parser.add_argument('--gene-trees-directory', help='Directory containing gene trees', required=True)
    parent_parser.add_argument('--clusters-exploded-directory', help='Directory containing exploded clusters', required=True)
#    parent_parser.add_argument('--mapping-files-directory', help='Directory containing mapping files', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # For each fasta file in the clusters-exploded-directory, read in the sequences, and write a mapping file
    # Record the mapping file path and the gene tree path in stdout
    print('[FAMILIES]')
    family_counter = 1
    for filename in os.listdir(args.clusters_exploded_directory):
        if filename.endswith(".faa"):
            # logging.info(f"Processing {filename}")
            # Don't write a mapping file, we just use underscore-separation
            # with open(os.path.join(args.clusters_exploded_directory, filename)) as f:
                # mapping_file_path = os.path.join(args.mapping_files_directory, filename.replace('.faa', '.mapping'))
                # with open(mapping_file_path, 'w') as mapping_file:
                #     for name, seq, qual in readfq(f):
                #         genome, gene_id = name.split('~')
                #         mapping_file.write(f"{name} {genome}\n")
            gene_tree_path = os.path.join(args.gene_trees_directory, filename+'.aln.contree')
            # - family_1
            # starting_gene_tree = gene_tree_path
            # mapping = mapping_file_path
            # BUT, don't worry about mapping file, just use underscores now
            print(f"- family_{family_counter}")
            print(f"starting_gene_tree = {gene_tree_path}")
            # print(f"mapping = {mapping_file_path}")
            family_counter += 1

    logging.info(f"Processed {family_counter-1} families")