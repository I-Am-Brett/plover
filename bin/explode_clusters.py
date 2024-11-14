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

    # bin/explode_clusters.py --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output.cluster_dir}
    parent_parser.add_argument('--mmseqs-clusters', help='mmseqs cluster fastaish file', required=True)
    parent_parser.add_argument('--proteome', help='proteome fasta file', required=True)
    parent_parser.add_argument('--output-directory', help='output directory', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read clusters as 2-column representative, member
    clusters = pl.read_csv(args.mmseqs_clusters, separator='\t')
    clusters.columns = ['representative','member']
    logging.info("Read in %d cluster+member entries from %d clusters" % (
        len(clusters), len(clusters.groupby('representative').count())))

    # Go through clusters, removing those that contain < 4 members
    ok_clusters = set(clusters.groupby('representative').count().filter(pl.col('count') >= 4)['representative'])
    logging.info("After removing clusters with < 4 members, %d clusters remain", len(ok_clusters))

    # Make a dict of rep -> members array
    rep_to_members = {}
    for row in clusters.rows(named=True):
        rep = row['representative']
        member = row['member']
        if rep not in ok_clusters:
            continue
        if rep not in rep_to_members:
            rep_to_members[rep] = []
        rep_to_members[rep].append(member)

    # Iterate through proteome, writing out each protein to its cluster
    logging.info("Reading proteome")
    name_to_seq = {}
    with open(args.proteome) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq

    # Create an output directory for singletons. in the same parent directory as the output directory
    #singleton_dir = os.path.join(os.path.dirname(args.output_directory), 'singletons')
    #os.makedirs(singleton_dir, exist_ok=True)

    logging.info("Writing out clusters")
    for rep, members in rep_to_members.items():
        num_unique_seqs = len(set([name_to_seq[member] for member in members]))
        #if num_unique_seqs < 2:
        #    with open(os.path.join(singleton_dir, rep + '.faa'), 'w') as out:
        #        for member in members:
        #            out.write('>' + member + '\n' + name_to_seq[member] + '\n')
        #else:
        with open(os.path.join(args.output_directory, rep + '.faa'), 'w') as out:
            for member in members:
                out.write('>' + member + '\n' + name_to_seq[member] + '\n')

    logging.info("Done the proteome")

        # Iterate through proteome, writing out each protein to its cluster
    logging.info("Reading nucleome")
    nucleome = args.proteome.replace('_proteomes.fasta', '_nucleomes.fasta')
    name_to_seq = {}
    with open(nucleome) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq

    # Create an output directory for singletons. in the same parent directory as the output directory
    #singleton_dir = os.path.join(os.path.dirname(args.output_directory), 'singletons')
    #os.makedirs(singleton_dir, exist_ok=True)

    logging.info("Writing out clusters")
    for rep, members in rep_to_members.items():
        num_unique_seqs = len(set([name_to_seq[member] for member in members]))
        #if num_unique_seqs < 2:
        #    with open(os.path.join(singleton_dir, rep + '.faa'), 'w') as out:
        #        for member in members:
        #            out.write('>' + member + '\n' + name_to_seq[member] + '\n')
        #else:
        with open(os.path.join(args.output_directory, rep + '_nucleotide.fna'), 'w') as out:
            for member in members:
                out.write('>' + member + '\n' + name_to_seq[member] + '\n')

    logging.info("Done")

