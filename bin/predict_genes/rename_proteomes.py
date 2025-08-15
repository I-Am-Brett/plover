#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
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
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")
    parent_parser.add_argument('--proteome-files', help='proteome files directory', required=True)
    parent_parser.add_argument('--hosts', help='hosts file', required=False)
    parent_parser.add_argument('--markers', help='markers file', required=False, default=None)
    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Iterate proteome file list
    genomes = set()
    
    # Crawl through the subfolder of the proteome files directory and add the filepaths to the list
    proteome_paths = []
    for root, dirs, files in os.walk(args.proteome_files):
        for file in files:
            if file.endswith('.faa') or file.endswith('.fasta') or file.endswith('_aa.fa'):
                proteome_paths.append(os.path.join(root, file))

    # If there is a hosts file, read it and save every proteome file path (every new line) to the end of the proteome_paths list
    if args.hosts and os.path.exists(args.hosts):
        with open(args.hosts, 'r') as f:
            for line in f:
                proteome = line.strip()
                if proteome and os.path.exists(proteome):
                    proteome_paths.append(proteome)
                else:
                    logging.warning(f"Host file entry {proteome} does not exist or is empty.")
    
    if args.markers and os.path.exists(args.markers):
        with open(args.markers, 'r') as f:
            proteome = f.readline().strip()
            if proteome and os.path.exists(proteome):
                proteome_paths.append(proteome)
            else:
                logging.warning(f"Markers file entry {proteome} does not exist or is empty.")

    for proteome in proteome_paths:
        gene_id = 0
        genome = os.path.basename(proteome).split('.')[0]
        # Use species names which do not contain underscores, so no speciesRax mapping file is required
        genome_name = genome.replace('_','')
        if genome_name in genomes:
            logging.error(f"Duplicate genome name {genome_name}")
            sys.exit(1)
        genomes.add(genome_name)

        with open(proteome) as proteome_file:
            for name, seq, qual in readfq(proteome_file):
                gene_id += 1
                print(f">{genome_name}_{gene_id}")
                print(seq)
