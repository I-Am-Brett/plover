import numpy as np
import pandas as pd
import argparse
from tqdm import tqdm
from make_gene_matrix import make_matrix
import datetime

print(f"make matrix {datetime.datetime.now()}")
matrix, nucleotides = make_matrix("/home/n10461116/work/Brett/4_PositiveControls/Viruses/ICTV_22_May/output/10_species_tree_generation/3/all_gene_trees.txt", "/home/n10461116/work/Brett/4_PositiveControls/Viruses/ICTV_22_May/output/10_species_tree_generation/3/gene_names.txt", "/home/n10461116/work/Brett/4_PositiveControls/Viruses/ICTV_22_May/output/10_species_tree_generation/genome_lists/set_3.txt")

print(f"make boolean matrix {datetime.datetime.now()}")
matrix = matrix.astype(bool)

print(f"make intersection {datetime.datetime.now()}")
intersect = matrix.T @ matrix

print(f"make rowsums {datetime.datetime.now()}")
rowsum = matrix.sum(axis=0)

print(f"make union {datetime.datetime.now()}")
union = rowsum[:, None] + rowsum[None, :] - intersect

print(f"make jaccard {datetime.datetime.now()}")
jaccard = intersect / union

print(f"make jaccard distance {datetime.datetime.now()}")
jaccard_dist = 1 - jaccard