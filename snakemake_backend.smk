import math
from snakemake.workflow import workflow
import os
import glob

# Assign config variables
# proteomes = config['proteomes']
nucleotides = config['nucleotides']
output_directory = os.path.join(config['output_directory'])
os.makedirs(output_directory, exist_ok=True)
with open(os.path.join(output_directory, 'nucleotide_list.txt'), 'w') as f:
    for item in nucleotides:
        f.write("%s\n" % item)
min_genes = config['min_genes']
gene_tree_type = config['gene_tree_type']
if gene_tree_type == 'fasttree' or gene_tree_type == 'iqtree':
    pass
else:
    raise ValueError("gene_tree_type must be 'fasttree' or 'iqtree'")
    exit()
organism_group = config['organism_group']
if organism_group == 'bacteria' or organism_group == 'virus':
    pass
else:
    raise ValueError("organism_group must be 'bacteria' or 'virus'")
    exit()
multi_copy_option = config['multi_copy_genes']
# Convert multi_copy_option to boolean
if multi_copy_option == True or multi_copy_option == False:
    pass
else:
    raise ValueError("multi_copy_option must be 'true' or 'false'")
    exit()

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
create_orf_chunks = f'{snakemake_dir}/create_orf_chunks.py'
orfFinder = f'{snakemake_dir}/ORFfinder'
rename_proteomes = f'{snakemake_dir}/rename_proteomes.py'
filter_orfs_py = f'{snakemake_dir}/overlapping_orfs.py'
explode_clusters = f'{snakemake_dir}/explode_clusters.py'
explode_new_clusters = f'{snakemake_dir}/explode_new_clusters.py'
subset_clusters = f'{snakemake_dir}/subset_clusters.py'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'
create_chunks = f'{snakemake_dir}/create_chunks.py'
monophyletic_tester = f'{snakemake_dir}/monophyletic_tester.py'
run_hhsearches = f'{snakemake_dir}/run_hhsearches.py'

print("Found {} nucleotides to process, writing to {}".format(len(nucleotides), output_directory))
        
rule all:
    input:
        f'{output_directory}/done/11_monophyleticity_test.done'

###########################
##### GENERATE CLUSTERS #####
###########################

include: f'{workflow.basedir}/plover_modules/gene_prediction.smk'
include: f'{workflow.basedir}/plover_modules/homology_detection.smk'
include: f'{workflow.basedir}/plover_modules/gene_cluster_reduction.smk'
include: f'{workflow.basedir}/plover_modules/gene_tree_prediction.smk'
include: f'{workflow.basedir}/plover_modules/speciesrax.smk'
# include: f'{workflow.basedir}/plover_modules/frankenstein/functional_group_creation.smk'
# include: f'{workflow.basedir}/plover_modules/frankenstein/sister_species_identification.smk'
# include: f'{workflow.basedir}/plover_modules/frankenstein/sister_species_reconciliation.smk'
