import os
from tqdm import tqdm
import pandas as pd
import argparse

def read_fasta_fastq(fp):
    """Generator function to read fasta or fastq records from a file pointer.
    Yields tuples of (name, sequence, quality) where quality is None for fasta records.
    """
    last = None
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

# Read args.input in the format clusterID,seqID where seqID is in the format genomeID_geneID
# Read args.proteome in the format >genomeID_geneID
# For each clusterID identify if it contains ONLY single-copy genes and is from at least 40% of the genomes.
# If it is, save the sequences to args.output/clusterID.fna

parser = argparse.ArgumentParser(description='Find ideal clusters to concatenate based on single-copy presence across genomes')
parser.add_argument('--input', type=str, help='the input file with clusterID,seqID', required=True)
parser.add_argument('--proteome', type=str, help='the proteome file in fasta format', required=True)
parser.add_argument('--output', type=str, help='the output directory for ideal clusters', required=True)
args = parser.parse_args()

input_df = pd.read_csv(args.input, header=None, names=['clusterID', 'seqID'], delimiter='\t')
proteome_dict = {}

# Read in the proteome file
with open(args.proteome, 'r') as f:
    last = None
    for name, seq, _ in read_fasta_fastq(f):
        proteome_dict[name] = seq
# Identify genomes
genomes = set()
for seqID in input_df['seqID']:
    if pd.notna(seqID):
        genomeID = '_'.join(seqID.split('_')[:-1])
        genomes.add(genomeID)
num_genomes = len(genomes)
print(f"Total genomes identified: {num_genomes}")

# Group by clusterID
grouped = input_df.groupby('clusterID')
ideal_clusters = []
for clusterID, group in tqdm(grouped, desc="Evaluating clusters"):
    seqIDs = [seqID for seqID in group['seqID'].tolist() if pd.notna(seqID)]
    genomeIDs = ['_'.join(seqID.split('_')[:-1]) for seqID in seqIDs]
    unique_genomes = set(genomeIDs)
    if len(unique_genomes) / num_genomes >= 0.2 and len(unique_genomes) == len(seqIDs):
        ideal_clusters.append((clusterID, seqIDs))

# Write ideal clusters to output directory
os.makedirs(args.output, exist_ok=True)
for clusterID, seqIDs in ideal_clusters:
    output_file = os.path.join(args.output, f"{clusterID}.fna")
    with open(output_file, 'w') as f:
        for seqID in seqIDs:
            if seqID in proteome_dict:
                f.write(f">{seqID}\n{proteome_dict[seqID]}\n")


print(f"Identified {len(ideal_clusters)} ideal clusters. Sequences written to {args.output}")