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
    parent_parser.add_argument('--multi-copy', help='whether to include multiple-copy genes or discard them (True / False)', required=True)
    parent_parser.add_argument('--organism', help='organism group', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Make the 3.0_chunks, and 3.1_original_clusters folders
    os.makedirs(args.output_directory, exist_ok=True)
    if args.organism != "bacteria":
        os.makedirs(os.path.join(args.output_directory, '3.0_chunks'), exist_ok=True)
        os.makedirs(os.path.join(args.output_directory, '3.1_original_clusters'), exist_ok=True)

    # Read clusters as 2-column representative, member
    clusters = pl.read_csv(args.mmseqs_clusters, separator='\t')
    clusters.columns = ['representative','member']
    logging.info("Read in %d cluster+member entries from %d clusters" % (
        len(clusters), len(clusters.groupby('representative').count())))

    # Go through clusters, removing those that contain < 4 members
    ok_clusters = set(clusters.groupby('representative').count().filter(pl.col('count') >= 0)['representative'])

    # Delete clusters if more than half the genes are multi-copy (I.E. there's only 10 species, but 16 genes).
    # Members are in the format {name}_{id}
    # We just need to check if the name is the same
    to_remove = []
    # if args.multi_copy == 'False':
    #     logging.info("Removing clusters with duplicate members")
    #     clusters = clusters.with_columns(pl.col('member').str.split('_').apply(lambda x: x[0]).alias('name'))
    #     # duplicate_clusters = (clusters.groupby(['representative', 'name']).count().filter(pl.col('count') > 1).select('representative').unique())
    #     # # ok_clusters = ok_clusters - set(to_remove)
    #     # ok_clusters = ok_clusters - set(duplicate_clusters['representative'])

    #         # Calculate the total number of members per cluster and the number of duplicates
    #     cluster_stats = (clusters.groupby(['representative', 'name']).count().with_columns(pl.when(pl.col('count') > 1).then(pl.col('count')).otherwise(0).alias('duplicates')).groupby('representative').agg([pl.col('duplicates').sum().alias('total_duplicates'),pl.col('count').sum().alias('total_members')]))
    #     duplicate_clusters = cluster_stats.filter(pl.col('total_duplicates') > (pl.col('total_members') / 2))['representative'] 
    #     ok_clusters = ok_clusters - set(duplicate_clusters)


    #logging.info("After removing clusters with < 4 members, %d clusters remain", len(ok_clusters))

    # Make a dict of rep -> members array
    logging.info("Creating rep to members dict")
    rep_to_members = {}
    for row in clusters.rows(named=True):
        rep = row['representative']
        member = row['member']
        if rep not in ok_clusters:
            continue
        if rep not in rep_to_members:
            rep_to_members[rep] = []
        rep_to_members[rep].append(member)

    # Iterate through the proteome, writing out each protein to its cluster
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
        if args.organism == 'bacteria': 
            if num_unique_seqs > 3:
                with open(os.path.join(args.output_directory, rep + '.faa'), 'w') as out:
                    for member in members:
                        out.write('>' + member + '\n' + name_to_seq[member] + '\n')
        else:
            with open(os.path.join(args.output_directory, "3.1_original_clusters", rep + '.faa'), 'w') as out:
                for member in members:
                    out.write('>' + member + '\n' + name_to_seq[member] + '\n')
        #if num_unique_seqs < 2:
        #    with open(os.path.join(singleton_dir, rep + '.faa'), 'w') as out:
        #        for member in members:
        #            out.write('>' + member + '\n' + name_to_seq[member] + '\n')
        #else:
        # with open(os.path.join(args.output_directory, "3.1_original_clusters", rep + '.faa'), 'w') as out:
        #     for member in members:
        #         out.write('>' + member + '\n' + name_to_seq[member] + '\n')

    logging.info("Done the proteome")

    # Run with os.scandir(directory) to get the file sizes.
    # Order the files by size
    # Make chunks so that the total size of the files in each chunk is less than 2MB
    # For files that are more than 2MB, just put them in their own chunk
    # Write the chunks to the 3.0_chunks directory
    if args.organism != 'bacteria':
        file_sizes = {}
        with os.scandir(os.path.join(args.output_directory, "3.1_original_clusters")) as entries:
            for entry in entries:
                file_sizes[entry.name] = entry.stat().st_size
        sorted_files = sorted(file_sizes.items(), key=lambda x: x[1])
        # print the first 10 files
        for file, size in sorted_files[:10]:
            logging.info(f"{file} {size}")
        total_size = 0
        chunk_num = 0
        chunk_files = []
        for file, size in sorted_files:
            if total_size + size > 5e5:
                with open(os.path.join(args.output_directory, "3.0_chunks", f"{chunk_num}"), 'w') as out:
                    for f in chunk_files:
                        out.write(f"{f}\n")
                total_size = 0
                chunk_files = []
                chunk_num += 1
            total_size += size
            file_without_extension = file.split('.')[0]
            chunk_files.append(file_without_extension)
        if chunk_files:
            with open(os.path.join(args.output_directory, "3.0_chunks", f"{chunk_num}"), 'w') as out:
                for f in chunk_files:
                    out.write(f"{f}\n")
    logging.info("Finished!")

    #     # Iterate through proteome, writing out each protein to its cluster
    # logging.info("Reading nucleome")
    # nucleome = args.proteome.replace('_proteomes.fasta', '_nucleomes.fasta')
    # name_to_seq = {}
    # with open(nucleome) as f:
    #     for name, seq, qual in readfq(f):
    #         name_to_seq[name] = seq

    # # Create an output directory for singletons. in the same parent directory as the output directory
    # #singleton_dir = os.path.join(os.path.dirname(args.output_directory), 'singletons')
    # #os.makedirs(singleton_dir, exist_ok=True)

    # logging.info("Writing out clusters")
    # for rep, members in rep_to_members.items():
    #     print(rep)
    #     print(members)
    #     num_unique_seqs = len(set([name_to_seq[member] for member in members]))
    #     #if num_unique_seqs < 2:
    #     #    with open(os.path.join(singleton_dir, rep + '.faa'), 'w') as out:
    #     #        for member in members:
    #     #            out.write('>' + member + '\n' + name_to_seq[member] + '\n')
    #     #else:
    #     with open(os.path.join(args.output_directory, rep + '_nucleotide.fna'), 'w') as out:
    #         for member in members:
    #             out.write('>' + member + '\n' + name_to_seq[member] + '\n')

    # logging.info("Done")

