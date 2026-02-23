import os
import argparse
from tqdm import tqdm

def read_fasta_fastq(fp):
    last = None
    while True:
        if not last:
            for l in fp:
                if l and l[0] in '>@':
                    last = l.rstrip("\n")
                    break
        if not last:
            break
        name = last[1:].partition(" ")[0]
        seqs, last = [], None
        for l in fp:
            if l and l[0] in '@+>':
                last = l.rstrip("\n")
                break
            seqs.append(l.rstrip("\n"))
        if not last or last[0] != '+':
            yield name, ''.join(seqs), None
            if not last:
                break
        else:
            seq, leng, qs = ''.join(seqs), 0, []
            for l in fp:
                qs.append(l.rstrip("\n"))
                leng += len(l.rstrip("\n"))
                if leng >= len(seq):
                    last = None
                    yield name, seq, ''.join(qs)
                    break
            if last:
                yield name, seq, None
                break

parser = argparse.ArgumentParser(
    description="Concatenate multiple gene family alignments into a single alignment per genome"
)
parser.add_argument('--input', type=str, required=True, help='input directory containing .bmge files')
parser.add_argument('--output', type=str, required=True, help='output concatenated alignment file')
args = parser.parse_args()

genome_sequences = {}
total_len_so_far = 0

bmge_files = sorted(f for f in os.listdir(args.input) if f.endswith('.bmge'))

for bmge_file in tqdm(bmge_files, desc="Processing .bmge files"):
    bmge_path = os.path.join(args.input, bmge_file)

    current_alignment = {}
    alignment_length = None

    with open(bmge_path, 'r') as f:
        for name, seq, _ in read_fasta_fastq(f):
            genome = name.split("_", 1)[0]   # key change: genomeID from genomeID_geneID

            if alignment_length is None:
                alignment_length = len(seq)
            elif len(seq) != alignment_length:
                raise ValueError(
                    f"{bmge_file}: sequences not same length (saw {len(seq)} vs expected {alignment_length})"
                )

            if genome in current_alignment:
                raise ValueError(
                    f"{bmge_file}: multiple records map to genome '{genome}' (e.g. paralogs). Decide a rule."
                )
            current_alignment[genome] = seq

    if alignment_length is None:
        # empty file: contributes nothing
        continue

    # extend existing genomes
    for genome in list(genome_sequences.keys()):
        genome_sequences[genome] += current_alignment.get(genome, "-" * alignment_length)

    # add new genomes (pad for previous families)
    for genome, seq in current_alignment.items():
        if genome not in genome_sequences:
            genome_sequences[genome] = ("-" * total_len_so_far) + seq

    total_len_so_far += alignment_length

with open(args.output, 'w') as out_f:
    for genome in sorted(genome_sequences.keys()):
        out_f.write(f">{genome}\n{genome_sequences[genome]}\n")
