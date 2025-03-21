#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os
from tqdm import tqdm
import shutil

def split_fasta(file_path, output_folder, max_size_mb):
    chunk_count = 0
    chunk_size = 0
    chunk_lines = []
    
    base_name = os.path.basename(file_path).split('.')[0]  # Extract base name
    output_prefix = os.path.join(output_folder, f"{base_name}_chunk")

    with open(file_path, 'r') as f:
        current_entry = []
        for line in tqdm(f, desc="Splitting up FASTA file"):
            if line.startswith(">"):
                if current_entry:
                    # Write the previous sequence if chunk size is exceeded
                    if chunk_size / (1024 * 1024) >= max_size_mb:
                        output_chunk = f"{output_prefix}{chunk_count}.fasta"
                        with open(output_chunk, 'w') as out_f:
                            out_f.writelines(chunk_lines)

                        # Reset chunk
                        chunk_lines = []
                        chunk_size = 0
                        chunk_count += 1
                    
                    chunk_lines.extend(current_entry)  # Add the previous sequence to the chunk
                    current_entry = []
                
            current_entry.append(line)
            chunk_size += len(line.encode('utf-8'))  # Accumulate chunk size
        
        # Write the last sequence if any
        if current_entry:
            chunk_lines.extend(current_entry)

        if chunk_lines:
            output_chunk = f"{output_prefix}{chunk_count}.fasta"
            with open(output_chunk, 'w') as out_f:
                out_f.writelines(chunk_lines)

if __name__ == '__main__':
    #Parse arguments
    parser = argparse.ArgumentParser(description='Look at the size of a hmmer consensus fasta file. Either split into chunks, or just move entirely.')
    parser.add_argument('--consensus', type=str, help='Path to the gene presence/absence matrix (CSV).')
    parser.add_argument('--output', type=str, help='Path to the output directory.')
    args = parser.parse_args()

    # First, identify the size of the consensus file (MB).
    consensus_file_size = os.path.getsize(args.consensus) / (1024*1024)

    os.makedirs(os.path.join(args.output), exist_ok = True)

    # If it's more than 20MB, split it up into chunks of ~5MB each. With a very big consensus file, comes a very very big concatenated hmms file. Better to overly split it up in this case.
    if consensus_file_size <= 20:
        shutil.move(args.consensus, os.path.join(args.output, os.path.splitext(os.path.basename(args.consensus))[0] + ".fasta"))
    else:
        split_fasta(args.consensus, args.output, 5)