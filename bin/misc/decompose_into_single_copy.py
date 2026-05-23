#!/usr/bin/env python3
__author__ = "OpenAI"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import math
from collections import Counter, defaultdict


def read_fasta(path):
    records = []
    current_id = None
    seq_chunks = []

    with open(path, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records.append((current_id, "".join(seq_chunks)))
                current_id = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)

    if current_id is not None:
        records.append((current_id, "".join(seq_chunks)))

    return records


def write_fasta(path, records, width=80):
    with open(path, "w", encoding="utf-8") as handle:
        for seq_id, seq in records:
            handle.write(f">{seq_id}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")


def extract_species_id(seq_id):
    if "_" not in seq_id:
        raise ValueError(
            f"Sequence ID '{seq_id}' does not match the expected format 'SpeciesID_GenePosition'."
        )
    return seq_id.rsplit("_", 1)[0]


def kmer_profile(sequence, k):
    sequence = sequence.upper()
    if len(sequence) < k:
        return Counter([sequence]) if sequence else Counter()
    return Counter(sequence[i:i + k] for i in range(len(sequence) - k + 1))


def cosine_similarity(profile_a, profile_b):
    if not profile_a or not profile_b:
        return 0.0

    shared = set(profile_a.keys()) & set(profile_b.keys())
    numerator = sum(profile_a[token] * profile_b[token] for token in shared)
    denom_a = math.sqrt(sum(value * value for value in profile_a.values()))
    denom_b = math.sqrt(sum(value * value for value in profile_b.values()))

    if denom_a == 0.0 or denom_b == 0.0:
        return 0.0
    return numerator / (denom_a * denom_b)


def choose_family_representative(records, k):
    profiles = {seq_id: kmer_profile(seq, k) for seq_id, seq in records}
    score_totals = {}

    for seq_id, _ in records:
        total = 0.0
        for other_id, _ in records:
            total += cosine_similarity(profiles[seq_id], profiles[other_id])
        score_totals[seq_id] = total

    representative_id = max(
        records,
        key=lambda item: (score_totals[item[0]], len(item[1]), item[0]),
    )[0]
    return representative_id, profiles, score_totals


def pick_single_copy_records(records, representative_id, profiles, score_totals):
    representative_profile = profiles[representative_id]
    by_species = defaultdict(list)

    for seq_id, seq in records:
        species_id = extract_species_id(seq_id)
        similarity = cosine_similarity(profiles[seq_id], representative_profile)
        by_species[species_id].append((seq_id, seq, similarity, score_totals[seq_id]))

    selected_ids = set()
    for species_id, candidates in by_species.items():
        best = max(
            candidates,
            key=lambda item: (item[2], item[3], len(item[1]), item[0]),
        )
        selected_ids.add(best[0])

    filtered_records = [(seq_id, seq) for seq_id, seq in records if seq_id in selected_ids]
    return filtered_records, by_species


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Collapse a gene-family FASTA to one sequence per species by choosing the "
            "sequence most similar to the family representative."
        )
    )
    parser.add_argument("--input", required=True, help="Input FASTA of one gene family.")
    parser.add_argument("--output", required=True, help="Output FASTA after multicopy collapse.")
    parser.add_argument(
        "--kmer-size",
        type=int,
        default=3,
        help="k-mer size for similarity scoring. Default: 3",
    )
    args = parser.parse_args()

    if args.kmer_size < 1:
        raise ValueError("--kmer-size must be at least 1.")

    records = read_fasta(args.input)
    if not records:
        raise ValueError(f"No FASTA records found in {args.input}")

    representative_id, profiles, score_totals = choose_family_representative(records, args.kmer_size)
    filtered_records, by_species = pick_single_copy_records(
        records,
        representative_id,
        profiles,
        score_totals,
    )
    write_fasta(args.output, filtered_records)

    total_species = len(by_species)
    duplicated_species = sum(1 for entries in by_species.values() if len(entries) > 1)
    discarded = len(records) - len(filtered_records)

    print(f"input_records={len(records)}")
    print(f"representative_id={representative_id}")
    print(f"species_count={total_species}")
    print(f"multicopy_species={duplicated_species}")
    print(f"kept_records={len(filtered_records)}")
    print(f"discarded_records={discarded}")
    print(f"output={args.output}")


if __name__ == "__main__":
    main()
