import math
from snakemake.workflow import workflow
import os
import glob

prepare_genome_list_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_disjoint_species.py')
get_sister_species_py = os.path.join(snakemake_dir, 'species_tree_generation', 'cluster_sister_species.py')
identify_subclades_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_subclades.py')
prepare_gene_trees_py = os.path.join(snakemake_dir, 'species_tree_generation', 'copy_and_prune_gene_trees.py')
frankenstein_py = os.path.join(snakemake_dir, 'species_tree_generation', 'combine_subclades.py')
monophyletic_tester = f'{snakemake_dir}/species_tree_generation/monophyletic_tester.py'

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
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 15, 4000),
    log:
        f"{log_dir}/10_species_tree_generation/prepare_genome_list.log"
    threads: 1
    shell:
        """
        mkdir -p {params.frankenstein_folder}
        mkdir -p {output.genome_list_folder}
        pypy {prepare_genome_list_py} --gene-trees {params.gene_trees_file} --gene-names {params.gene_trees_names} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list} --frankenstein-folder {params.frankenstein_folder} &> {log}
        """

def detect_disjoint_sets(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    #disjoint_sets = expand(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    disjoint_sets = expand(f'{done_dir}/12_taxonomy_comparison/'+'{disjoint_set}_test_known_taxonomy.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

checkpoint count_species_per_disjoint_set:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        count_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/species_count.txt',
        done_file = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_count.done'),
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
        if int(species_count) > 10:
            return f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/copy_species_tree_large.done'
        elif int(species_count) >= 4:
            return f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/copy_species_tree_small.done'
        else:
            return f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/too_few_species.done'


###############################################
##### SPECIESRAX ONLY (NO SUBCLADE DETECTION) #####
###############################################

rule ony_speciesrax_prepare_gene_trees:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/set_'+'{disjoint_set}.txt',
    output:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
        speciesrax_families_done = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.done'),
    params:
        gene_tree_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        gene_trees_dir = f'{output_directory}/8_gene_trees',
    threads: 1,
    run:
        # Read the gene tree names
        with open(params.gene_tree_names, 'r') as f:
            gene_tree_names = f.read().strip().split('\n')
        gene_tree_names = [name.split('.')[0] for name in gene_tree_names]
        
        # Map the gene tree names to their corresponding paths
        # gene tree paths are in the format: {params.gene_trees_dir}/{first 2 characters of gene tree name}/{3rd and 4th characters of gene tree name}/{gene tree name}.contree where genes that are not enough characters are in the format: {params.gene_trees_dir}/{gene tree name}.contree or {params.gene_trees_dir}/{first 2 characters of gene tree name}/{gene tree name}.contree
        gene_tree_paths = []
        for gene_tree_name in gene_tree_names:
            if len(gene_tree_name) >= 4:
                path = f"{params.gene_trees_dir}/{gene_tree_name[:2]}/{gene_tree_name[2:4]}/{gene_tree_name}.contree"
            elif len(gene_tree_name) == 2 or len(gene_tree_name) == 3:
                path = f"{params.gene_trees_dir}/{gene_tree_name[:2]}/{gene_tree_name}.contree"
            elif len(gene_tree_name) == 1:
                path = f"{params.gene_trees_dir}/{gene_tree_name}.contree"
            gene_tree_paths.append(path)
        
        with open(output.speciesrax_families, 'w') as f:
            f.write("[FAMILIES]\n")
            for i, gene_tree_path in enumerate(gene_tree_paths):
                f.write(f"- family_{str(i)}\n")
                f.write(f"starting_gene_tree = {gene_tree_path}\n")

rule only_speciesrax_run_speciesrax:
    input:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
        speciesrax_families_done = f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.done'),
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/9_gene_trees_clean/contrees.txt', 50, 16000),
    threads: 5
    shell:
        """
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder}
        """

rule copy_species_tree_small_trees:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/copy_species_tree_small.done'),
    params:
        species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/species_trees/species_tree_quartet_support.newick',
        output_species_tree_dir = f'{output_directory}/11_final_species_trees/',
    shell:
        """
        cp {input} {params.output_species_tree_dir}/set_{wildcards.disjoint_set}_species_tree.newick
        """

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

#####################################################
##### FRANKENSTEIN TREE GENERATION (OVER 1500 SPECIES) #####
#####################################################

rule cluster_sister_species:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'),
    conda:
        "pandas"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 15, 4000),
    params:
        sister_species_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/',
        gene_trees_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        original_clusters = f'{output_directory}/3_final_homolog_clusters.tsv',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.log',
    threads: 1
    shell:
        """
        mkdir -p {params.sister_species_dir}
        python {get_sister_species_py} --genomes {input} --sister-species-dir {params.sister_species_dir} --original-clusters {params.original_clusters} &> {log}
        """

rule prepare_gene_trees_backbone:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_genes/backbone.done'),
    params:
        genes_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        genes_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        gene_preparation_type = 'backbone',
        gene_tree_output_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees',
        family_output_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/',
        backbone_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/sister_species_representatives.csv',
        species = f'{output_directory}/10_species_tree_generation/'+'genome_lists/set_{disjoint_set}.txt',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 4, 4000), 
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_backbone_tree_genes.log',
    shell:
        """
        mkdir -p {params.gene_tree_output_dir}
        mkdir -p {params.family_output_dir}
        pypy {prepare_gene_trees_py} --clusters {params.backbone_species} --output-families {params.family_output_dir} --output-genes {params.gene_tree_output_dir} --genes {params.genes_file} --type {params.gene_preparation_type} --genes-key {params.genes_names} --species {params.species} &> {log}
        """

rule run_speciesrax_backbone:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_genes/backbone.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 8, 16000),
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_backbone.txt',
    threads: 10
    shell:
        """
        mkdir -p {params.speciesrax_folder}
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.speciesrax_folder}
        """

rule identify_subclades:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done'),
    conda:
        "pypy"
    resources:
        runtime = "2h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    params:
        maximum_sp = 1500,
        sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/sister_species_clusters.csv',
        reps = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/sister_species_representatives.csv',
        speciesrax_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone/species_trees/inferred_species_tree.newick',
        output_clades = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/tree_subclades.csv',
        output_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/backbone.tree',
        gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        gene_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        genome_list = f'{output_directory}/10_species_tree_generation/genome_lists/set_'+'{disjoint_set}.txt',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.log',
    shell:
        """
        pypy {identify_subclades_py} --gene-trees {params.gene_trees} --gene-names {params.gene_names} --genome-list {params.genome_list} --maximum {params.maximum_sp} --sisters {params.sister_species} --reps {params.reps} --backbone {params.speciesrax_tree} --output-clades {params.output_clades} --output-tree {params.output_tree} &> {log}
        """

checkpoint prepare_subclade_gene_trees:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done'
    output:
        directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades'),
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_gene_trees.done'),
    params:
        gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        gene_trees_frank_type = 'subclades',
        clusters_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/tree_subclades.csv',
        gene_tree_output_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees/',
        family_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades',
        species = f'{output_directory}/10_species_tree_generation/'+'genome_lists/set_{disjoint_set}.txt',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_gene_trees.log',
    shell:
        """
        mkdir -p {params.family_output}
        pypy {prepare_gene_trees_py} --clusters {params.clusters_file} --species {params.species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type} --genes-key {params.gene_trees_names} &> {log}
        """

def detect_subclade_family_files(wildcards):
    checkpoint_output = checkpoints.prepare_subclade_gene_trees.get(**wildcards).output[0]
    family_files = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
    return [family_file for family_file in family_files]

rule speciesrax_subclades:
    input:
        f"{output_directory}/10_species_tree_generation/"+"{disjoint_set}/families/subclades/families_{family_file}.txt",
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "2d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 25, 4000),
    threads: 20
    params:
        output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}'),
    shell:
        """
        mpiexec -np {threads} generax --families {input} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
        """

rule speciesrax_subclades_done:
    input:
        detect_subclade_family_files,
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_gene_trees.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/all_speciesrax.done')

rule combine_subclades:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/all_speciesrax.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    params:
        output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/final_species_tree.nwk',
        species_tree_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/',
        tree_backbone = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/backbone.tree',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.log',
    shell:
        """
        pypy {frankenstein_py} --input {params.species_tree_folder} --backbone {params.tree_backbone} --output {params.output_file} &> {log}
        """

rule prepare_families_file_for_final_support:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_families_file_for_final_support.done'),
    params:
        gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        families_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/final_families.txt',
        gene_tree_dir = f'{output_directory}/8_gene_trees',
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    run:
        # Read the gene tree names
        with open(params.gene_trees_names, 'r') as f:
            gene_tree_names = f.read().strip().split('\n')
        
        # Map the gene tree names to their corresponding paths (be mindful of the fact that some gene trees may not have enough characters to be in a subfolder)
        gene_tree_paths = []
        for gene_tree_name in gene_tree_names:
            if len(gene_tree_name) >= 4:
                path = f"{params.gene_tree_dir}/{gene_tree_name[:2]}/{gene_tree_name[2:4]}/{gene_tree_name}.contree"
            elif len(gene_tree_name) == 2 or len(gene_tree_name) == 3:
                path = f"{params.gene_tree_dir}/{gene_tree_name[:2]}/{gene_tree_name}.contree"
            elif len(gene_tree_name) == 1:
                path = f"{params.gene_tree_dir}/{gene_tree_name}.contree"
            gene_tree_paths.append(path)
        
        # Write the families file
        with open(params.families_file, 'w') as f:
            f.write("[FAMILIES]\n")
            for i, gene_tree_path in enumerate(gene_tree_paths):
                f.write(f"- family_{str(i)}\n")
                f.write(f"starting_gene_tree = {gene_tree_path}\n")

rule apply_support_values:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_families_file_for_final_support.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/apply_support_values.done'),
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support'),
        final_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/final_species_tree.nwk',
        families_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/final_families.txt',
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 16000),
    threads: 20
    shell:
        """
        mpiexec -np {threads} generax --families {params.families_file} --strategy SKIP --si-strategy EVAL --species-tree {params.final_tree} --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder}
        """

rule copy_species_tree_large_trees:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/apply_support_values.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/copy_species_tree_large.done'),
    params:
        species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support/species_trees/species_tree_quartet_support.newick',
        output_species_tree_dir = f'{output_directory}/11_final_species_trees/',
    shell:
        """
        mkdir -p {params.output_species_tree_dir}
        ln -s {params.species_tree} {params.output_species_tree_dir}/set_{wildcards.disjoint_set}_species_tree.newick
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

rule test_known_taxonomy:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/disjoint_set_species_tree.done'
    output:
        touch(f'{done_dir}/12_taxonomy_comparison/'+'{disjoint_set}_test_known_taxonomy.done'),
    params:
        species_tree = f'{output_directory}/11_final_species_trees/set_'+'{disjoint_set}_species_tree.newick',
        output_tree = f'{output_directory}/11_final_species_trees/set_'+'{disjoint_set}_species_tree_with_known_taxonomy.nexus',
        output_test_results = f'{output_directory}/12_taxonomy_comparison/'+'{disjoint_set}',
        known_taxonomy = {taxonomies}
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    log:
        f'{log_dir}/12_taxonomy_comparison/'+'{disjoint_set}_test_known_taxonomy.log',
    shell:
        """
        # Check if the species tree file exists
        if [ ! -f {params.species_tree} ]; then
            echo "Species tree file {params.species_tree} does not exist. Skipping known taxonomy test." >> {log}
            exit 0
        fi
        mkdir -p {params.output_test_results}
        pypy {monophyletic_tester} --species-tree {params.species_tree} --known-taxonomy {params.known_taxonomy} --output-tree {params.output_tree} --output-test-results {params.output_test_results} &> {log}
        """

rule disjoint_sets_done:
    input: 
        detect_disjoint_sets
    output:
        touch(f'{done_dir}/12_taxonomy.done')








# import math
# from snakemake.workflow import workflow
# import os
# import glob

# ##### TODO: ADD OUGROUP TO CONFIG AND ALLOW FOR, "IF OUTGROUP: OUTGROUP_CMD = F"--OUTGROUP {OUTGROUP}"
# prepare_genome_list_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_disjoint_species.py')
# get_sister_species_py = os.path.join(snakemake_dir, 'species_tree_generation', 'cluster_sister_species.py')
# identify_subclades_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_subclades.py')
# prepare_gene_trees_py = os.path.join(snakemake_dir, 'species_tree_generation', 'copy_and_prune_gene_trees.py')
# frankenstein_py = os.path.join(snakemake_dir, 'species_tree_generation', 'combine_subclades.py')
# monophyletic_tester = f'{snakemake_dir}/species_tree_generation/monophyletic_tester.py'

# checkpoint prepare_genome_list:
#     input:
#         gene_trees_cleaned = f'{done_dir}/9_all_gene_trees_compressed.done',
#         chosen_paths=f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset'
#     output:
#         genome_list_folder=directory(f'{output_directory}/10_species_tree_generation/genome_lists'),
#         done_file=touch(f'{done_dir}/10_species_tree_generation/prepare_genome_list.done'),
#     params:
#         gene_trees_file = f'{output_directory}/9_gene_trees_clean/contrees.txt',
#         gene_trees_names = f'{output_directory}/9_gene_trees_clean/contree_ids.txt',
#         full_nucleotide_list = f'{output_directory}/nucleotide_list.txt',
#         original_matrix = f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv',
#         frankenstein_folder = f'{output_directory}/10_species_tree_generation',
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 15, 4000),
#     log:
#         f"{log_dir}/10_species_tree_generation/prepare_genome_list.log"
#     threads: 1
#     shell:
#         """
#         mkdir -p {params.frankenstein_folder}
#         mkdir -p {output.genome_list_folder}
#         pypy {prepare_genome_list_py} --gene-trees {params.gene_trees_file} --gene-names {params.gene_trees_names} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list} --frankenstein-folder {params.frankenstein_folder} &> {log}
#         """

# def detect_disjoint_sets(wildcards):
#     checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
#     disjoint_sets = expand(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
#     return [disjoint_set for disjoint_set in disjoint_sets]

# rule cluster_sister_species:
#     input:
#         f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'),
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 45, 4000),
#     params:
#         sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/all_clusters.csv',
#         threshold_analysis = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/threshold_analysis.csv',
#         reps_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/reps.csv',
#         master_tree_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master_tree_species.txt',
#         sister_species_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/',
#         gene_trees_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
#         gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
#     log:
#         f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/sister_species/cluster_sister_species.log',
#     threads: 20
#     shell:
#         """
#         mkdir -p {params.sister_species_dir}
#         pypy {get_sister_species_py} --genomes {input} --gene-trees {params.gene_trees_file} --gene-names {params.gene_trees_names} --threads {threads} --output-clusters {params.sister_species} --output-thresholds {params.threshold_analysis} --reps {params.reps_output} --master-tree {params.master_tree_species} &> {log}
#         """

# rule prepare_gene_trees_master:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_master_genes.done'),
#     params:
#         master_tree_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master_tree_species.txt',
#         gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
#         gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
#         gene_trees_frank_type = 'master',
#         gene_tree_output_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees/',
#         family_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families',
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000), 
#     log:
#         f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_master_genes.log',
#     shell:
#         """
#         mkdir -p {params.gene_tree_output_folder}
#         mkdir -p {params.family_output}
#         pypy {prepare_gene_trees_py} --species {params.master_tree_species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type} --genes-key {params.gene_trees_names} &> {log}
#         """

# rule run_speciesrax:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_master_genes.done'
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master.done'),
#     conda:
#         "generax-v2.0.4"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 16000),
#     threads: 1
#     params:
#         true_output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master'),
#         general_output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax'),
#         family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_master.txt',
#     shell:
#         """
#         mkdir {params.general_output_speciesrax_folder} -p
#         mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.true_output_speciesrax_folder}
#         """

# rule identify_subclades:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master.done',
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done'),
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
#     params:
#         maximum_sp = 1200,
#         sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/all_clusters.csv',
#         reps = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/reps.csv',
#         speciesrax_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master/species_trees/inferred_species_tree.newick',
#         output_clades = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/refined_clades.csv',
#         output_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master.tree',
#     log:
#         f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.log',
#     shell:
#         """
#         pypy {identify_subclades_py} --maximum {params.maximum_sp} --sisters {params.sister_species} --reps {params.reps} --master {params.speciesrax_tree} --output-clades {params.output_clades} --output-tree {params.output_tree} {outgroup_cmd} &> {log}
#         """

# checkpoint prepare_gene_trees:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done',
#     output:
#         directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades'),
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_genes.done'),
#     params:
#         gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
#         gene_trees_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
#         gene_trees_frank_type = 'subclades',
#         gene_tree_output_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees/',
#         family_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades',
#         species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/refined_clades.csv',
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000), 
#     log:
#         f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_gene_trees.log',
#     shell:
#         """
#         mkdir -p {params.family_output}
#         pypy {prepare_gene_trees_py} --species {params.species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type} --genes-key {params.gene_trees_names} &> {log}
#         """

# def detect_family_files(wildcards):
#     checkpoint_output = checkpoints.prepare_gene_trees.get(**wildcards).output[0]
#     checkpoint_output_done = checkpoints.prepare_gene_trees.get(**wildcards).output[1]
#     family_files = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
#     return [family_file for family_file in family_files]

# rule speciesraxes:
#     input:
#         f"{output_directory}/10_species_tree_generation/"+"{disjoint_set}/families/subclades/families_{family_file}.txt",
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done'),
#     conda:
#         "generax-v2.0.4"
#     resources:
#         runtime = "2d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 25, 4000), 
#     threads: 1
#     params:
#         output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}'),
#     shell:
#         """
#         mpiexec -np {threads} generax --families {input} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
#         """

# rule speciesraxes_done:
#     input:
#         detect_family_files,
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_genes.done'
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/speciesrax.done')

# rule combine_subclades:
#     input:
#         speciesraxes_done = f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/speciesrax.done',
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done'),
#     conda:
#         "pypy"
#     resources:
#         runtime = "1d",
#         mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000), 
#     params:
#         output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/frankenstein_tree.tree',
#         speciesrax_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/',
#         master_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master.tree.nwk',
#     log:
#         f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.log',
#     shell:
#         """
#         pypy {frankenstein_py} --input {params.speciesrax_folder} --master {params.master_tree} --output {params.output_file} &> {log}
#         """

# rule prepare_families_file_for_final_support:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done',
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/families_file_for_final_support.done'),
#     params:
#         gene_trees_folder = f'{output_directory}/8_gene_trees',
#         output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_for_final_support.txt',
#     resources:
#         runtime = "2d",
#         mem_mb = lambda wildcards, input: get_mem_mb_crawler(wildcards, input, f'{output_directory}/8_gene_trees', '.contree', 150, 4000),
#     run:
#         # Create the families file.

#         # Loop through the gene trees folder
#         gene_paths = []
#         for root, dirs, files in os.walk(os.path.join(params.gene_trees_folder)):
#             for file in files:
#                 if file.endswith(".contree"):
#                     gene_paths.append(os.path.join(root, file))

#         # Write the families file
#         with open(os.path.join(params.output_file), 'w') as fam_file:
#             fam_file.write(f"[FAMILIES]\n")
#             # Loop through each gene tree
#             for i, file in enumerate(gene_paths):
#                 fam_file.write(f"- family_"+str(i)+"\n")
#                 fam_file.write(f"starting_gene_tree = "+file+"\n")

# rule provide_support_values:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/families_file_for_final_support.done',
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/support_values.done'),
#     conda:
#         "generax-v2.0.4"
#     params:
#         speciesrax_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support',
#         frankenstein_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/frankenstein_tree.tree',
#         families_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_for_final_support.txt',
#     shell:
#         """
#         generax --families {params.families_file} --strategy SKIP --si-strategy EVAL --species-tree {params.frankenstein_tree} --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder} 
#         """

# rule copy_species_tree:
#     input:
#         f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/support_values.done'
#     output:
#         touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_tree_copied.done'),
#         final_tree = f'{output_directory}/final_species_trees/'+'plover_species_tree_{disjoint_set}.nwk',
#     params:
#         species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support/species_trees/species_tree_quartet_support.newick',
#         output_folder = f'{output_directory}/final_species_trees/',
#     shell:
#         """
#         mkdir -p {params.output_folder}
#         cp {params.species_tree} {output.final_tree}
#         """

# rule test_known_taxonomy:
#     input:
#         species_tree = f'{output_directory}/final_species_trees/'+'plover_species_tree_{disjoint_set}.nwk',
#         taxonomy = {taxonomies}
#     output:
#         touch(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done')
#     conda:
#         f"{snakemake_envs}/monophyletic_tester.yml"
#     params:
#         mono_output = f'{output_directory}/11_monophyletic_test/'+'disjoint_set_{disjoint_set}/',
#     shell:
#         'mkdir -p {params.mono_output} && python {monophyletic_tester} --tree {input.species_tree} --tax {input.taxonomy} --output {params.mono_output}/monophyleticity_test.tsv'

# rule cluster_done:
#     input:
#         detect_disjoint_sets
#     output:
#         touch(f'{done_dir}/12_plover.done')

