#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

from Bio import SeqIO
from collections import defaultdict
from scipy.cluster.hierarchy import linkage, fcluster
import numpy as np
from tqdm import tqdm
import argparse
import os

def read_fasta(file_path):
    """ Read a FASTA file and return a dictionary with species-wise sequences. """
    species_dict = defaultdict(list)
    
    for record in SeqIO.parse(file_path, "fasta"):
        header = record.id
        species, gene = header.split("_", 1)  # Split header into species and gene
        species_dict[species].append((gene, str(record.seq)))  # Store sequences under their species

    return species_dict

def filter_contained_sequences(species_dict):
    """ Identify sequences that are fully contained within another sequence from the same species. """
    filtered_species_dict = defaultdict(list)
    
    for species, sequences in species_dict.items():
        kept_sequences = []
        sequences_sorted = sorted(sequences, key=lambda x: len(x[1]), reverse=True)  # Sort by length descending
        
        for i, (gene1, seq1) in enumerate(sequences_sorted):
            is_contained = any(seq1 in seq2 for j, (gene2, seq2) in enumerate(sequences_sorted) if i != j)
            if not is_contained:
                kept_sequences.append((gene1, seq1))

        filtered_species_dict[species] = kept_sequences

    return filtered_species_dict

def write_fasta(output_file, clustered_species_dict):
    """ Write the filtered sequences to a new FASTA file. """
    with open(output_file, "w") as f:
        for species, sequences in clustered_species_dict.items():
            for gene, seq in sequences:
                if len(seq) > 0:
                    f.write(f">{species}_{gene}\n{seq}\n")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Filter overlapping ORFs from a FASTA file.")
    parser.add_argument("--input", help="Input FASTA file")
    parser.add_argument("--output", help="Output FASTA file")
    args = parser.parse_args()

    input_fasta = os.path.join(args.input)
    output_fasta = os.path.join(args.output, os.path.basename(input_fasta))
    print(f"Input file: {input_fasta}")
    exit(1) # Exit with "fail" status

    species_dict = read_fasta(input_fasta)
    print(f"Species Dict: {species_dict}")
    exit(1) # Exit with "fail" status
    filtered_species_dict = filter_contained_sequences(species_dict)
    print(f"Filtered Species Dict: {filtered_species_dict}")
    exit(1) # Exit with "fail" status
    write_fasta(output_fasta, filtered_species_dict)
    print(f"Filtered sequences written to {output_fasta}")
    exit(1) # Exit with "success" status