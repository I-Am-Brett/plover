#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import csv
import glob
import os
from collections import defaultdict


def read_supercluster_map(path):
    super_to_reps = defaultdict(list)
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) < 2:
                continue
            super_id = row[0].strip()
            rep_id = row[1].strip()
            if not super_id or not rep_id:
                continue
            # tolerate optional header
            if super_id.lower() == "supercluster" and rep_id.lower() == "mmseqs2cluster":
                continue
            if rep_id not in super_to_reps[super_id]:
                super_to_reps[super_id].append(rep_id)
    return super_to_reps


def read_fasta(path):
    seqs = {}
    current = None
    chunks = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    seqs[current] = "".join(chunks)
                current = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if current is not None:
        seqs[current] = "".join(chunks)
    return seqs


def wrap_seq(seq, width=80):
    for i in range(0, len(seq), width):
        yield seq[i:i + width]


def sort_key(s):
    return (0, int(s)) if s.isdigit() else (1, s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Create one FASTA per PLM supercluster with MMseqs2 representative sequences.")
    parser.add_argument("--supercluster-map", required=True, help="CSV: supercluster,mmseqs2cluster")
    parser.add_argument("--rep-fasta", required=True, help="MMseqs2 representative FASTA")
    parser.add_argument("--output-dir", required=True, help="Directory for supercluster FASTAs")
    parser.add_argument("--summary", required=True, help="Summary CSV output path")
    args = parser.parse_args()

    if not os.path.exists(args.supercluster_map):
        raise FileNotFoundError(args.supercluster_map)
    if not os.path.exists(args.rep_fasta):
        raise FileNotFoundError(args.rep_fasta)

    os.makedirs(args.output_dir, exist_ok=True)

    # Remove stale FASTA files from previous runs
    for old_file in glob.glob(os.path.join(args.output_dir, "supercluster_*.fasta")):
        try:
            os.remove(old_file)
        except OSError:
            pass

    super_to_reps = read_supercluster_map(args.supercluster_map)
    rep_seqs = read_fasta(args.rep_fasta)

    rows = []
    total_written = 0
    for super_id in sorted(super_to_reps.keys(), key=sort_key):
        rep_ids = super_to_reps[super_id]
        found = [rid for rid in rep_ids if rid in rep_seqs]
        missing = len(rep_ids) - len(found)

        out_fasta = os.path.join(args.output_dir, f"supercluster_{super_id}.fasta")
        with open(out_fasta, "w", encoding="utf-8") as out:
            for rid in found:
                out.write(f">{rid}\n")
                for frag in wrap_seq(rep_seqs[rid], 80):
                    out.write(f"{frag}\n")

        total_written += len(found)
        rows.append(
            {
                "supercluster": super_id,
                "num_reps_in_map": len(rep_ids),
                "num_reps_written": len(found),
                "num_missing_reps": missing,
                "fasta_path": out_fasta,
            }
        )

    with open(args.summary, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "supercluster",
                "num_reps_in_map",
                "num_reps_written",
                "num_missing_reps",
                "fasta_path",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"superclusters={len(super_to_reps)}")
    print(f"total_rep_sequences_written={total_written}")
    print(f"summary={args.summary}")
