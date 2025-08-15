import pandas as pd
import numpy as np
import argparse
import os
from collections import defaultdict, Counter
from tqdm import tqdm
import re
import logging
import datetime
import csv
from scipy.sparse import csr_matrix
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
import networkx as nx
from itertools import combinations
#from constraint_solver import solve_for_reps

# Build the binary matrix
def make_matrix(original_clusters, nucleotide_list):
    logging.info("Reading nucleotide list and mapping genome IDs to file paths")
    nucleotides = {}
    with open(nucleotide_list, 'r') as f:
        for line in tqdm(f, desc="Processing genomes", unit="file"):
            file_path = line.strip()
            genome_id = os.path.basename(file_path).split('.')[0]
            genome_id = re.sub(r'\W|_', '', genome_id)
            nucleotides[genome_id] = file_path

    all_species = sorted(nucleotides.keys())
    species_to_idx = {sp: idx for idx, sp in enumerate(all_species)}

    logging.info("Reading original clusters file")
    gene_tree_names = set()
    species_to_gene_family_names = defaultdict(set)
    with open(original_clusters, 'r') as input_tsv:
        reader = csv.reader(input_tsv, delimiter='\t')
        for row in tqdm(reader, desc="Processing gene names"):
            gene_family_name, species_geneid = row[0], row[1]
            species_name = species_geneid.split('_')[0]
            gene_tree_names.add(gene_family_name)
            if species_name in all_species:
                species_to_gene_family_names[species_name].add(gene_family_name)

    gene_tree_names = sorted(gene_tree_names)
    gene_tree_indices = {name: idx for idx, name in enumerate(gene_tree_names)}
    species_to_gene_family_indices = {
        sp: [gene_tree_indices[gene_name] for gene_name in species_to_gene_family_names[sp]]
        for sp in all_species
    }

    logging.info("Building binary matrix")
    binary_matrix = np.zeros((len(gene_tree_names), len(all_species)), dtype=bool)
    for species, gene_indices in tqdm(species_to_gene_family_indices.items(), desc="Building binary matrix", total=len(all_species)):
        binary_matrix[gene_indices, species_to_idx[species]] = True
    
    # Identify any rows that are all False
    empty_rows = np.all(binary_matrix == False, axis=1)

    # Delete all empty rows, and the corresponding gene_tree_indices
    empty_row_indices = np.where(empty_rows)[0]
    gene_tree_indices = {name: idx for idx, name in enumerate(gene_tree_names) if idx not in empty_row_indices}
    binary_matrix = binary_matrix[~empty_rows]

    return binary_matrix, nucleotides, gene_tree_indices

# Calculate Jaccard distance matrix
def make_jaccard_distances(matrix):
    logging.info("Making matrix sparse")
    sparse_matrix = csr_matrix(matrix)
    intersect = sparse_matrix.T @ sparse_matrix
    rowsum = sparse_matrix.sum(axis=0).A1
    union = rowsum[:, None] + rowsum[None, :] - intersect.toarray()
    jaccard_sim = intersect.toarray() / union
    jaccard_dist = 1 - jaccard_sim
    np.fill_diagonal(jaccard_dist, 0.0)
    return jaccard_dist

# Analyze hierarchical clustering at many thresholds
def analyse_clusters(jaccard_dist, species_names, output_csv_path, mymethod):
    logging.info("Performing hierarchical clustering")
    condensed = squareform(jaccard_dist)
    linkage_matrix = linkage(condensed, method=mymethod)
    thresholds = np.linspace(0, 1, 10001)
    stats = []

    for threshold in tqdm(thresholds, desc="Clustering at thresholds"):
        cluster_ids = fcluster(linkage_matrix, t=threshold, criterion='distance')
        cluster_sizes = Counter(cluster_ids)
        counts = list(cluster_sizes.values())

        total_clusters = len(cluster_sizes)
        one = counts.count(1)
        two = counts.count(2)
        three = counts.count(3)
        four_or_more = sum(1 for x in counts if x >= 4)
        max_cluster = max(counts)
        expectation = one + 2 * two + 3 * three + 3 * four_or_more

        stats.append({
            "threshold": round(threshold, 3),
            "total_clusters": total_clusters,
            "clusters_with_1": one,
            "clusters_with_2": two,
            "clusters_with_3": three,
            "clusters_with_4_or_more": four_or_more,
            "max_cluster_size": max_cluster,
            "expectation": expectation
        })

    df = pd.DataFrame(stats)
    df.to_csv(output_csv_path, index=False)
    logging.info(f"Cluster stats written to: {output_csv_path}")
    return df

# Select optimal threshold and assign clusters
def analyse_thresholds(thresholds_df, jaccard_dist, output_clusters, species_names):
    filtered_df = thresholds_df[
        (thresholds_df['expectation'] <= 1500) &
        (thresholds_df['max_cluster_size'] <= 1500)
    ]

    if filtered_df.empty:
        logging.info("No thresholds meet the criteria.")
        with open(output_clusters, 'w') as f:
            f.write("No clusters meet the criteria.\n")
        exit(1)

    optimal_threshold = filtered_df['threshold'].min()
    logging.info(f"Optimal threshold found: {optimal_threshold}")

    condensed = squareform(jaccard_dist)
    linkage_matrix = linkage(condensed, method='ward')
    cluster_ids = fcluster(linkage_matrix, t=optimal_threshold, criterion='distance')
    cluster_dict = defaultdict(list)
    for species, cluster_id in zip(species_names, cluster_ids):
        cluster_dict[cluster_id].append(species)

    with open(output_clusters, 'w') as f:
        for cluster_id, members in cluster_dict.items():
            for member in members:
                f.write(f"{cluster_id},{member}\n")

    logging.info(f"Clusters written to: {output_clusters}")
    return cluster_dict

# Argument parsing
parser = argparse.ArgumentParser(description='Cluster closely related species based on gene content.')
parser.add_argument('--genomes', type=str, required=True, help='Path to the genome list (newline-separated).')
parser.add_argument('--sister-species-dir', type=str, required=True, help='Directory to save sister species outputs.')
parser.add_argument('--original-clusters', type=str, required=True, help='Path to the original clusters file.')
args = parser.parse_args()

# Logging setup
loglevel = logging.INFO
logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

# Main workflow
matrix, nucleotides, genes_list = make_matrix(args.original_clusters, args.genomes)

gene_names = list(genes_list.keys())

jaccard_dist = make_jaccard_distances(matrix)
# Save the Jaccard distance matrix
jaccard_df = pd.DataFrame(jaccard_dist, index=list(nucleotides.keys()), columns=list(nucleotides.keys()))
#jaccard_df.to_csv(os.path.join(args.sister_species_dir, 'jaccard_distances_og.csv'))
threshold_df = analyse_clusters(jaccard_dist, list(nucleotides.keys()), os.path.join(args.sister_species_dir, 'cluster_analysis.csv'), 'complete')
output_clusters = os.path.join(args.sister_species_dir, 'sister_species_clusters.csv')
ancestral_clusters = analyse_thresholds(threshold_df, jaccard_dist, output_clusters, list(nucleotides.keys()))
#ancestral_clusters = pd.read_csv(output_clusters, header=None, names=['cluster_id', 'species']).groupby('cluster_id')['species'].apply(list).to_dict()
chosen_reps = solve_for_reps(jaccard_dist, matrix, ancestral_clusters, gene_names)
# Map chosen representatives to clusters
representatives = defaultdict(set)
for cluster_id, members in ancestral_clusters.items():
    for rep in chosen_reps:
        if rep in members:
            representatives[cluster_id].add(rep)

# Output representatives
rep_outfile = os.path.join(args.sister_species_dir, "sister_species_representatives.csv")
with open(rep_outfile, 'w') as f:
    writer = csv.writer(f)
    writer.writerow(["cluster_id", "representative"])
    for cluster_id, reps in representatives.items():
        for rep in sorted(reps):
            writer.writerow([cluster_id, rep])

logging.info(f"Representatives written to: {rep_outfile}")































































































# #!/usr/bin/env python3
# __author__ = "Brett Babec"
# __license__ = "GPL3"
# __maintainer__ = "Brett Babec"
# __email__ = "brettbabec@gmail.com"
# __status__ = "Development"

# import pandas as pd
# import numpy as np
# import argparse
# import os
# from collections import defaultdict, Counter
# import scipy.cluster.hierarchy as sch
# import scipy.spatial.distance as ssd
# from tqdm import tqdm
# import re
# import logging
# import datetime
# from sklearn.metrics import pairwise_distances
# from scipy.sparse import csc_matrix
# import csv
# from make_gene_matrix import make_matrix


# def make_jaccard_distances(matrix, threads):
#     # Convert the matrix from boolean to integer
#     logging.info("Formatting the matrix...")
#     matrix = matrix.to_numpy()
#     matrix = matrix.astype(bool)
#     matrix_array = matrix.T

#     # Computing the binary matrix
#     logging.info("Computing the Jaccard matrix...")
#     distances = pairwise_distances(matrix_array, metric='jaccard', n_jobs=threads)
#     sqr_distances = ssd.squareform(distances, checks=False)
#     linkage = sch.linkage(sqr_distances, method='complete')

#     return distances, linkage


# # Extract the clusters from the linkage matrix using a given threshold
# def extract_clusters(linkage, threshold, nucleotides):
#     clusters = sch.fcluster(linkage, threshold, criterion='distance')
#     cluster_dict = defaultdict(list)
#     for species, cluster in zip(nucleotides, clusters):
#         cluster_dict[cluster].append(species)
#     return cluster_dict


# def loop_over_thresholds(linkage, threshold, threshold_clusters, nucleotides):
#     # Initialize tqdm progress bar
#     threshold = 1
#     total_steps = int(threshold / 0.001) + 1
#     with tqdm(total=total_steps, desc="Processing thresholds", unit=" iterations") as pbar:
#         while threshold >= 0:
#             # Extract clusters for the current threshold
#             cluster_dict = extract_clusters(linkage, threshold, nucleotides)
            
#             # Get the cluster sizes
#             cluster_sizes = [len(members) for members in cluster_dict.values()]
#             counter = Counter(cluster_sizes)
#             total_clusters = len(cluster_dict)
#             clusters_with_1 = counter[1]
#             clusters_with_2 = counter[2]
#             clusters_with_3 = counter[3]
#             clusters_with_4_or_more = sum(1 for size in cluster_sizes if size >= 4)
#             expectation = (clusters_with_1 +
#                 (2 * clusters_with_2) +
#                 (3 * clusters_with_3) +
#                 (3 * clusters_with_4_or_more))
#             max_species_in_cluster = max(cluster_sizes) if cluster_sizes else 0

#             # Append the cluster information to the dataframe using pd.concat
#             new_row = pd.DataFrame([{'Threshold': threshold,
#                 'Total Clusters': total_clusters,
#                 'Clusters with 1 Species': clusters_with_1,
#                 'Clusters with 2 Species': clusters_with_2,
#                 'Clusters with 3 Species': clusters_with_3,
#                 'Clusters with 4 or more Species': clusters_with_4_or_more,
#                 'Expected Species in Rep Tree': expectation,
#                 'Max Species in a Cluster': max_species_in_cluster}])
#             threshold_clusters = pd.concat([threshold_clusters, new_row], ignore_index=True)
            
#             # Decrease the threshold by 0.001
#             threshold = round(threshold - 0.001, 3)
#             pbar.update(1)  # Update the progress bar
    
#     return threshold_clusters


# def analyse_thresholds(threshold_clusters, output_clusters):
#         # In the threshold_clusters dataframe, disregard any rows with...
#         # Expected species in rep tree > 1,500
#         # Max species in a cluster > 1,200
#         threshold_clusters = threshold_clusters[(threshold_clusters['Expected Species in Rep Tree'] <= 1500) & (threshold_clusters['Max Species in a Cluster'] <= 1500)]

#         # Check if the dataframe is empty
#         if threshold_clusters.empty:
#             logging.info("\n\n\nThere are ZERO thresholds that make clusters with 1,500 or fewer species in the rep tree and 1,200 or fewer species in a single cluster.")
#             exit(1)
        
#         # Find the optimal threshold (the lowest threshold left)
#         optimal_threshold = threshold_clusters['Threshold'].min()
#         logging.info(f"The optimal threshold is {optimal_threshold}.")

#         # Extract the clusters for the optimal threshold
#         final_clusters = extract_clusters(linkage, optimal_threshold, nucleotides)
#         logging.info(f"Extracted {len(final_clusters)} clusters for the optimal threshold.")

#         # Write the clusters to a file (one cluster per line, cluster ID is column 1, species ID is column 2)
#         with open(output_clusters, 'w') as f:
#             for cluster in final_clusters.keys():
#                 for species in final_clusters[cluster]:
#                     f.write(f'{cluster},{species}\n')
        
#         return final_clusters



# def generate_clusters(linkage, threshold, nucleotides, output_clusters, output_thresholds):
#     threshold_clusters = pd.DataFrame(columns=['Threshold', 'Total Clusters', 'Clusters with 1 Species', 'Clusters with 2 Species', 'Clusters with 3 Species', 'Clusters with 4 or more Species', 'Expected Species in Rep Tree', 'Max Species in a Cluster'])
#     threshold_clusters = loop_over_thresholds(linkage, threshold, threshold_clusters, nucleotides)
#     threshold_clusters.to_csv(output_thresholds, index=False)
#     final_clusters = analyse_thresholds(threshold_clusters, output_clusters)

#     if len(final_clusters) < 4:
#         logging.warning(f"Only {len(final_clusters)} cluster/s detected at optimal threshold. Reassigning each species to its own cluster.")
#         new_cluster_dict = {}
#         all_species = [species for cluster in final_clusters.values() for species in cluster]
#         for idx, species in enumerate(all_species, start=1):
#             new_cluster_dict[idx] = [species]
#         final_clusters = new_cluster_dict

#     return final_clusters


# # Identify the species that is most similar to the other species in the cluster
# def find_most_intra_similar(cluster, jaccard, current_cluster):
#     min_avg_distance = float('inf')
#     most_intra_similar = None

#     for species in current_cluster:
#         distances = [jaccard.loc[species, other] for other in current_cluster if other != species]
#         avg_distance = sum(distances) / len(distances)
#         if avg_distance < min_avg_distance:
#             min_avg_distance = avg_distance
#             most_intra_similar = species

#     return most_intra_similar

# # Identify the species that is most dissimilar to the other species in the cluster
# def find_most_intra_dissimilar(cluster, jaccard, current_cluster, most_intra_similar):
#     max_avg_distance = -1
#     most_intra_dissimilar = None

#     for species in current_cluster:
#         distances = [jaccard.loc[species, other] for other in current_cluster if other != species]
#         avg_distance = sum(distances) / len(distances)
#         if avg_distance > max_avg_distance:
#             max_avg_distance = avg_distance
#             most_intra_dissimilar = species
#     return most_intra_dissimilar

# def find_most_inter_similar(cluster, jaccard, current_cluster, most_intra_similar, most_intra_dissimilar):
#     min_avg_inter_distance = float('inf')
#     most_inter_similar = None

#     all_other_species = []
#     for species_list in cluster_dict.values():
#         if species_list != current_cluster:
#             all_other_species.extend(species_list)

#     for species in current_cluster:
#         distances = [jaccard.loc[species, other] for other in all_other_species]
#         avg_distance = sum(distances) / len(distances)
#         if avg_distance < min_avg_inter_distance:
#             min_avg_inter_distance = avg_distance
#             most_inter_similar = species
#     return most_inter_similar

# def elect_representatives(cluster_dict, jaccard_matrix, current_cluster):
#     # For each cluster, find the three species that best fit the following categories:
#     # 1. The species that is most similar to the other species in the cluster
#     # 2. The species that is most dissimilar to the other species in the cluster
#     # 3. The species that is most similar to the species in the other clusters
#     # Find the species that is most similar to the other species in the cluster
#     most_intra_similar = find_most_intra_similar(cluster, jaccard_matrix, current_cluster)
    
#     # Find the species that is most dissimilar to the other species in the cluster
#     most_intra_dissimilar = find_most_intra_dissimilar(cluster, jaccard_matrix, current_cluster, most_intra_similar)

#     # Find the species that is most similar to the species in the other clusters
#     most_inter_similar = find_most_inter_similar(cluster, jaccard_matrix, current_cluster, most_intra_similar, most_intra_dissimilar)

#     return most_intra_similar, most_intra_dissimilar, most_inter_similar

# if __name__ == '__main__':

#     parser = argparse.ArgumentParser(description='Cluster closely related species (sister species) based on MASH distances.')
#     parser.add_argument('--genomes', type=str, help='Path to the genome list (newline-separated).')
#     parser.add_argument('--gene-names', type=str, help='Path to the gene tree IDs .txt')
#     parser.add_argument('--gene-trees', type=str, help='Path to the gene trees .txt')
#     parser.add_argument('--threshold', type=float, help='MASH distance threshold for sister species.')
#     parser.add_argument('--output-clusters', type=str, help='Path to the cluster output file.')
#     parser.add_argument('--output-thresholds', type=str, help='Path to the threshold analysis output file.')
#     parser.add_argument('--reps', type=str, help='Path to the reps output file.')
#     parser.add_argument('--master-tree', type=str, help='Path to the master tree file.')
#     parser.add_argument('--threads', type=int, help='Number of threads to use.')
#     args = parser.parse_args()

#     loglevel = logging.INFO
#     logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

#     matrix, nucleotides = make_matrix(args.gene_trees, args.gene_names, args.genomes)

#     # Make the Jaccard distances matrix + linkage tree
#     distances, linkage = make_jaccard_distances(matrix, args.threads)

#     logging.info("Extracting clusters...")
#     # Get the clusters
#     cluster_dict = generate_clusters(linkage, args.threshold, nucleotides, args.output_clusters, args.output_thresholds)

    
#     # Save the Jaccard distance matrix
#     #jaccard_matrix = pd.DataFrame(ssd.squareform(distances), index=nucleotides, columns=nucleotides)
#     jaccard_matrix = pd.DataFrame(distances, index=nucleotides, columns=nucleotides)
#     #jaccard_matrix.to_csv(args.jaccard)


#     # Now, for each cluster (with 4 or more species), we need to identify the three following species:
#     # 1. The species that is most similar to the other species in the cluster
#     # 2. The species that is most dissimilar to the other species in the cluster
#     # 3. The species that is most similar to the species in the other clusters
#     # It is likely that there will be some overlap between these species, but we want to identify the species that best fits each category, beginning with the first category.
#     # Once a species is assigned to a category, it cannot be assigned to another category.
#     # The output will be a tab-separated file with the following columns:
#     # 1. Cluster ID, 2. Intra_Similar, 3. Intra_Dissimilar, 4. Inter_Similar
#     # The output file will be written to the same directory as the cluster file.
#     # The output file will be named 'sister_species_board_members.tsv'
    
#     #2. Disregard clusters with less than 4 species
#     trimmed_cluster_dict = {k:v for k,v in cluster_dict.items() if len(v) >= 4}

#     #3. Create a dictionary to store the board members
#     board_members = {}

#     #4. For each cluster, elect the board members
#     for cluster, species in tqdm(trimmed_cluster_dict.items()):
#         most_intra_similar, most_intra_dissimilar, most_inter_similar = elect_representatives(trimmed_cluster_dict, jaccard_matrix, species)
#         board_members[cluster] = [most_intra_similar, most_intra_dissimilar, most_inter_similar]

#     #5. Write the board members to a file
#     with open(args.reps, 'w') as f:
#         f.write('Cluster,Intra_Similar,Intra_Dissimilar,Inter_Similar\n')
#         for cluster, members in board_members.items():
#             f.write(f'{cluster},{members[0]},{members[1]},{members[2]}\n')
    
#     # Now, create a .txt list (newline-separated) of the following species: all the board members, and all the species in clusters with 3 or fewer species
#     # This is the master tree file
#     master_tree_species = set()
#     for cluster, species in cluster_dict.items():
#         if len(species) <= 3:
#             master_tree_species.update(species)
#     for members in board_members.values():
#         master_tree_species.update(members)
#     with open(args.master_tree, 'w') as f:
#         for species in sorted(master_tree_species):
#             f.write(f'{species}\n')