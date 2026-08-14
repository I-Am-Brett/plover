import math
from snakemake.workflow import workflow
import os
import glob

prepare_genome_list_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_disjoint_species.py')
taxa_sampling_py = os.path.join(snakemake_dir, 'species_tree_generation', 'perform_taxa_sampling.py')
get_sister_species_py = os.path.join(snakemake_dir, 'species_tree_generation', 'cluster_sister_species.py')
identify_subclades_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_subclades.py')
prepare_gene_trees_py = os.path.join(snakemake_dir, 'species_tree_generation', 'copy_and_prune_gene_trees.py')
frankenstein_py = os.path.join(snakemake_dir, 'species_tree_generation', 'combine_subclades.py')
annotate_tree_py = os.path.join(snakemake_dir, 'species_tree_generation', 'annotate_tree.py')

###############################################################################################
###### IDENTIFY DISJOINT SETS (NO SHARED GENES WITH OTHER SETS) AND HOW MANY SPECIES ARE IN EACH SET ######
###############################################################################################

checkpoint prepare_genome_list:
    input:
        gene_trees_cleaned = f'{done_dir}/9_all_gene_trees_compressed.done',
        chosen_paths=f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset'
    output:
        genome_list_folder=directory(f'{output_directory}/10_species_tree_generation/genome_lists'),
        done_file=touch(f'{done_dir}/10_species_tree_generation/prepare_genome_list.done'),
    params:
        gene_trees_file = f'{output_directory}/9_gene_trees_clean/contrees.txt',
        gene_trees_names = f'{output_directory}/9_gene_trees_clean/contree_ids.txt',
        full_nucleotide_list = f'{output_directory}/nucleotide_list.txt',
        original_matrix = f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv',
        frankenstein_folder = f'{output_directory}/10_species_tree_generation',
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "8h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000),
    log:
        f"{log_dir}/10_species_tree_generation/prepare_genome_list.log"
    benchmark:
        f'{benchmarks_dir}/10_species_tree_generation/prepare_genome_list.txt'
    threads: 1
    shell:
        """
        mkdir -p {params.frankenstein_folder}
        mkdir -p {output.genome_list_folder}
        python {prepare_genome_list_py} --gene-trees {params.gene_trees_file} --gene-names {params.gene_trees_names} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list} --frankenstein-folder {params.frankenstein_folder} &> {log}
        """

def detect_disjoint_sets(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    #disjoint_sets = expand(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    disjoint_sets = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/annotation.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

checkpoint count_species_per_disjoint_set:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        count_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/species_count.txt',
        done_file = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_count.done'),
    resources:
        runtime = "3h",
    run:
        # Count the number of species in the disjoint set
        with open(input[0], 'r') as f:
            species_count = len(f.readlines())
        
        # Write the count to the output file
        with open(output.count_file, 'w') as f:
            f.write(str(species_count))

def detect_species_count(wildcards):
    checkpoint_output = checkpoints.count_species_per_disjoint_set.get(**wildcards).output[0]
    with open(checkpoint_output, 'r') as f:
        species_count = f.read().strip()
        if int(species_count) >= 4:
            return f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.done'
        else:
            return f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/too_few_species.done'


###############################################
##### SPECIESRAX ONLY (NO SUBCLADE DETECTION) #####
###############################################

include: f'{workflow.basedir}/plover_modules/species_tree_generation_submodules/speciesrax_only.smk'

############################
##### NOT ENOUGH SPECIES #####
############################

rule not_enough_species:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_count.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/too_few_species.done'),
    shell:
        """
        echo "Not enough species in set {wildcards.disjoint_set} to generate a species tree." >> {output_directory}/10_species_tree_generation/{wildcards.disjoint_set}/not_enough_species_for_tree.txt
        """

################
##### FINISH #####
################

rule disjoint_set_species_tree_done:
    input:
        detect_species_count,
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_count.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/disjoint_set_species_tree.done')

rule annotate_final_tree:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/disjoint_set_species_tree.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/annotation.done'),
    params:
        species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/species_trees/species_tree_quartet_support.newick',
        output_tree_folder = f'{output_directory}/11_final_species_trees',
        output_tree = f'{output_directory}/11_final_species_trees/'+'{disjoint_set}',
        gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        gene_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        genome_list = f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
        bad_length = 0,
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    log:
        f'{log_dir}/11_annotate_tree/'+'{disjoint_set}_annotate_tree.log',
    benchmark:
        f'{benchmarks_dir}/11_annotate_tree/'+'{disjoint_set}_annotate_tree.txt'
    shell:
        """
        # Check if the species tree file exists
        if [ ! -f {params.species_tree} ]; then
            echo "Species tree file {params.species_tree} does not exist. Skipping known taxonomy test." >> {log}
            exit 0
        fi
        mkdir -p {params.output_tree_folder}
        python {annotate_tree_py} --species-tree {params.species_tree} --output {params.output_tree} --gene-trees {params.gene_trees} --gene-names {params.gene_names} --genome-list {params.genome_list} --bad-length {params.bad_length} &> {log}
        """

rule disjoint_sets_done:
    input: 
        detect_disjoint_sets
    output:
        touch(f'{done_dir}/plover.done')