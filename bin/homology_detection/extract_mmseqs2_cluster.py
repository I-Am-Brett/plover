#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import datetime
import os
import re
import logging
from collections import defaultdict
import heapq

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
    # Set up the argument parser
    parser = argparse.ArgumentParser(description='Create chunks of files')
    parser.add_argument('--all-clusters', type=str, required=True, help='Path to the mmseqs2 file')
    parser.add_argument('--proteomes', type=str, required=True, help='Path to the proteomes file')
    parser.add_argument('--mmseqs2-cluster', type=str, required=True, help='Active mmseqs2 cluster to extract')
    args = parser.parse_args()

    #1 Check if the input files exist
    if not os.path.exists(args.proteomes) or not os.path.exists(args.all_clusters):
        exit(1)

    #2 Create a mapping from mmseqs2 IDs to sequences
    name_to_seq = {}
    with open(args.proteomes) as f:
        for name, seq, qual in readfq(f):
            name_to_seq[name] = seq
    mmseqs2_to_seqs = defaultdict(list)
    with open(args.all_clusters) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                mmseqs2_id = parts[0]
                if mmseqs2_id == args.mmseqs2_cluster:
                    gene = parts[1]
                    seq = name_to_seq.get(gene, None)
                    if seq:
                        mmseqs2_to_seqs[mmseqs2_id].append(seq)
    
    for mmseqs2_id, seqs in mmseqs2_to_seqs.items():
        for seq in seqs:
            print(f">{mmseqs2_id}\n{seq}")
    