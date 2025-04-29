import sys

def read_fasta_sequences(file_path):
    sequences = []
    seq = ""
    with open(file_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue  # Skip completely empty lines
            if line.startswith(">"):
                if seq:
                    sequences.append(seq)
                    seq = ""
            else:
                seq += line.replace(" ", "")  # Remove all internal spaces
        if seq:
            sequences.append(seq)
    return sequences

if __name__ == "__main__":
    fasta_file = sys.argv[1]
    sequences = read_fasta_sequences(fasta_file)
    unique_sequences = set(sequences)
    print(len(unique_sequences))