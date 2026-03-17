#!/usr/bin/env python3

import argparse
import csv
from collections import defaultdict
from itertools import chain


TRUE_BOOLEAN_TOKENS = {"true", "1", "t", "yes", "y"}
FALSE_BOOLEAN_TOKENS = {"false", "0", "f", "no", "n", ""}
ALL_BOOLEAN_TOKENS = TRUE_BOOLEAN_TOKENS | FALSE_BOOLEAN_TOKENS


class DisjointSetUnion:
    def __init__(self, item_count):
        self.parent_by_item_index = list(range(item_count))
        self.rank_by_item_index = [0] * item_count

    def find_root_index(self, item_index):
        if self.parent_by_item_index[item_index] != item_index:
            self.parent_by_item_index[item_index] = self.find_root_index(self.parent_by_item_index[item_index])
        return self.parent_by_item_index[item_index]

    def merge_indices(self, left_item_index, right_item_index):
        left_root_index, right_root_index = self.find_root_index(left_item_index), self.find_root_index(right_item_index)
        if left_root_index == right_root_index:
            return
        if self.rank_by_item_index[left_root_index] < self.rank_by_item_index[right_root_index]:
            self.parent_by_item_index[left_root_index] = right_root_index
        elif self.rank_by_item_index[left_root_index] > self.rank_by_item_index[right_root_index]:
            self.parent_by_item_index[right_root_index] = left_root_index
        else:
            self.parent_by_item_index[right_root_index] = left_root_index
            self.rank_by_item_index[left_root_index] += 1


def is_recognized_boolean_token(raw_value): return raw_value.strip().lower() in ALL_BOOLEAN_TOKENS


def parse_boolean_token(raw_value, csv_row_number, species_name):
    normalized_token = raw_value.strip().lower()
    if normalized_token in TRUE_BOOLEAN_TOKENS:
        return True
    if normalized_token in FALSE_BOOLEAN_TOKENS:
        return False
    raise ValueError(
        f"Invalid boolean value '{raw_value}' at CSV row {csv_row_number}, species '{species_name}'. "
        "Expected one of: True/False, 1/0, yes/no."
    )


def find_species_start_column(header_cells, first_data_row):
    if not header_cells:
        raise ValueError("Input CSV has no header row.")
    if not first_data_row:
        return 1 if header_cells[0].strip() == "" else 0
    if header_cells[0].strip() == "":
        return 1
    return 1 if not is_recognized_boolean_token(first_data_row[0]) else 0


def normalize_row_width(row_cells, expected_cell_count): return (row_cells + [""] * expected_cell_count)[:expected_cell_count]


def find_disjoint_species(input_csv):
    with open(input_csv, "r", newline="") as handle:
        csv_reader = csv.reader(handle)
        header_cells = next(csv_reader, None)
        if header_cells is None:
            raise ValueError("Input CSV is empty.")

        first_data_row = next(csv_reader, None)
        species_start_column = find_species_start_column(header_cells, first_data_row)

        species_names = [name.strip() for name in header_cells[species_start_column:]]
        if not species_names:
            raise ValueError("No species columns were found in the input CSV.")
        if any(name == "" for name in species_names):
            raise ValueError("Found one or more empty species names in the header.")

        species_unions = DisjointSetUnion(len(species_names))
        expected_column_count = species_start_column + len(species_names)
        data_rows = chain([first_data_row], csv_reader) if first_data_row is not None else csv_reader

        for csv_row_number, row_cells in enumerate(data_rows, start=2):
            species_presence_cells = normalize_row_width(row_cells, expected_column_count)[species_start_column:]
            present_species_indices = [
                species_index
                for species_index, raw_value in enumerate(species_presence_cells)
                if parse_boolean_token(raw_value, csv_row_number, species_names[species_index])
            ]
            if len(present_species_indices) > 1:
                anchor_species_index = present_species_indices[0]
                for species_index in present_species_indices[1:]:
                    species_unions.merge_indices(anchor_species_index, species_index)

    species_names_by_root_index = defaultdict(list)
    for species_index, species_name in enumerate(species_names):
        species_names_by_root_index[species_unions.find_root_index(species_index)].append(species_name)
    ordered_species_groups = sorted((sorted(group) for group in species_names_by_root_index.values()), key=lambda group: group[0])
    return [
        (species_name, disjoint_set_id)
        for disjoint_set_id, species_group in enumerate(ordered_species_groups)
        for species_name in species_group
    ]


def write_assignments(assignments, output_csv):
    with open(output_csv, "w", newline="") as handle: csv.writer(handle).writerows([["species", "disjoint_set_id"], *assignments])


def main():
    parser = argparse.ArgumentParser(description="Identify disjoint sets of species from a gene-by-species boolean matrix. Columns are species and rows are genes.")
    parser.add_argument("--input", required=True, help="Input CSV matrix file.")
    parser.add_argument("--output", required=True, help="Output CSV with columns: species,disjoint_set_id.")
    args = parser.parse_args()

    assignments = find_disjoint_species(args.input)
    write_assignments(assignments, args.output)
    num_sets = len({set_id for _, set_id in assignments})
    print(f"Wrote {len(assignments)} species assignments across {num_sets} disjoint sets to {args.output}")


if __name__ == "__main__":
    main()
