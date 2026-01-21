import os
from tqdm import tqdm
import ete3
import argparse
import pandas as pd

parser = argparse.ArgumentParser(description="Calculate taxon concordance scores for all taxonomic groups in a species tree.")
parser.add_argument("--tree", required=True, help="Path to the species tree file in Newick format.")
parser.add_argument("--tax", required=True, help="Path to the taxonomy csv file.")
parser.add_argument("--output", required=True, help="Path to the output file for taxon concordance scores.")
args = parser.parse_args()

# Load the species tree.
species_tree = ete3.Tree(args.tree, format=1)

# Load the taxonomy data, first column is ID and should match the names in the tree.
taxonomy_df = pd.read_csv(args.tax, delimiter="\t")

# Filter the taxonomy dataframe to include only taxa present in the species tree.
tree_taxa = set(leaf.name for leaf in species_tree.get_leaves())
taxonomy_df = taxonomy_df[taxonomy_df['ID'].isin(tree_taxa)].reset_index(drop=True)

# Prune off any taxa from the species tree that are not present in the taxonomy dataframe.
valid_taxa = set(taxonomy_df['ID'])
species_tree.prune([leaf.name for leaf in species_tree.get_leaves() if leaf.name in valid_taxa])

def pruned_tree_for_rank(full_tree: ete3.Tree, tax_df: pd.DataFrame, rank: str) -> ete3.Tree:
    """
    Return a COPY of the tree pruned to exclude leaves that are Unclassified (or NaN) at this rank.
    Leaves not present in tax_df are assumed already pruned earlier.
    """
    t = full_tree.copy(method="deepcopy")

    # IDs that are classified at this rank
    classified_ids = set(
        tax_df.loc[
            tax_df[rank].notna() & (tax_df[rank] != "Unclassified"),
            "ID"
        ]
    )

    # Keep only classified leaves for this rank
    leaves_to_keep = [leaf.name for leaf in t.get_leaves() if leaf.name in classified_ids]

    # If nothing/too little survives, return the pruned tree anyway (caller can handle)
    if len(leaves_to_keep) == 0:
        # prune([]) will error; just return an empty-ish tree copy with all leaves removed manually
        for leaf in t.get_leaves():
            leaf.detach()
        return t

    t.prune(leaves_to_keep, preserve_branch_length=True)
    return t

# Prepare a dictionary to hold taxon concordance scores.
taxon_concordance_scores = {}

for rank in taxonomy_df.columns:
    if rank == 'ID':
        continue

    taxon_concordance_scores[rank] = {}

    # Work on a per-rank tree where Unclassified leaves are removed
    rank_tree = pruned_tree_for_rank(species_tree, taxonomy_df, rank)

    # Only consider groups that are not Unclassified / NaN
    unique_groups = taxonomy_df[rank].dropna().unique()
    unique_groups = [g for g in unique_groups if g != "Unclassified"]

    for group in tqdm(unique_groups, desc=f"Processing rank: {rank}"):
        group_taxa = taxonomy_df.loc[taxonomy_df[rank] == group, 'ID'].tolist()

        # After removing Unclassified leaves, some group taxa might be missing (edge cases)
        rank_tree_leaves = set(leaf.name for leaf in rank_tree.get_leaves())
        group_taxa = [t for t in group_taxa if t in rank_tree_leaves]

        if len(group_taxa) == 0:
            taxon_concordance_scores[rank][group] = 0.0
            continue

        if len(group_taxa) == 1:
            taxon_concordance_scores[rank][group] = 1.0
            continue

        try:
            mrca = rank_tree.get_common_ancestor(group_taxa)
        except Exception:
            taxon_concordance_scores[rank][group] = 0.0
            continue

        descendant_names = [leaf.name for leaf in mrca.get_leaves()]

        group_member_count = sum(1 for name in descendant_names if name in set(group_taxa))
        total_descendant_count = len(descendant_names)

        taxon_concordance_scores[rank][group] = group_member_count / total_descendant_count if total_descendant_count else 0.0

# Write the taxon concordance scores to the output file.
with open(args.output, 'w') as out_file:
    out_file.write("Rank,Group,Taxon_Concordance_Score\n")
    for rank, groups in taxon_concordance_scores.items():
        for group, score in groups.items():
            out_file.write(f"{rank},{group},{score}\n")

# Write a modified output file in the format: Rank, Group, Count_at_Rank, Count_in_Group, Taxon_Concordance_Score
with open(args.output.replace('.csv', '_detailed.csv'), 'w') as out_file:
    out_file.write("Rank,Group,Count_at_Rank,Count_in_Group,Taxon_Concordance_Score\n")
    for rank in taxonomy_df.columns:
        if rank == 'ID':
            continue
        unique_groups = taxonomy_df[rank].dropna().unique()
        unique_groups_filtered = [g for g in unique_groups if g != "Unclassified"]
        count_at_rank = len(unique_groups_filtered)

        for group in unique_groups_filtered:
            group_taxa = taxonomy_df[taxonomy_df[rank] == group]['ID'].tolist()
            count_in_group = len(group_taxa)
            taxon_concordance_score = taxon_concordance_scores.get(rank, {}).get(group, 0.0)
            out_file.write(f"{rank},{group},{count_at_rank},{count_in_group},{taxon_concordance_score}\n")
