#!/usr/bin/env python3
__author__ = "Brett Babec"
__license__ = "GPL3"
__maintainer__ = "Brett Babec"
__email__ = "brettbabec@gmail.com"
__status__ = "Development"

import argparse
import os

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--input', help='input folder', required=True)
    parent_parser.add_argument('--output', help='output folder', required=True)
    args = parent_parser.parse_args()

    file_sizes = {}
    with os.scandir(os.path.join(args.input)) as entries:
        for entry in entries:
            file_sizes[entry.name] = entry.stat().st_size
    sorted_files = sorted(file_sizes.items(), key=lambda x: x[1])
    total_size = 0
    chunk_num = 0
    chunk_files = []
    for file, size in sorted_files:
        if total_size + size > 5e5:
            with open(os.path.join(args.output, f"{chunk_num}"), 'w') as out:
                for f in chunk_files:
                    out.write(f"{f}\n")
            total_size = 0
            chunk_files = []
            chunk_num += 1
        total_size += size
        file_without_extension = file.split('.')[0]
        chunk_files.append(file_without_extension)
    if chunk_files:
        with open(os.path.join(args.output, f"{chunk_num}"), 'w') as out:
            for f in chunk_files:
                out.write(f"{f}\n")