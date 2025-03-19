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
taxonomies = f'{workflow.basedir}/taxonomies'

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