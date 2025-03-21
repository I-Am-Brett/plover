import math
from snakemake.workflow import workflow
import os
import glob

prepare_genome_list_py = '/home/n10461116/git/plover/bin/frankenstein/prepare_genome_list.py'
get_sister_species_py = '/home/n10461116/git/plover/bin/frankenstein/determine_sister_species_from_mash.py'
add_outgroups_py = '/home/n10461116/git/plover/bin/frankenstein/add_outgroups.py'
prepare_gene_trees_py = '/home/n10461116/git/plover/bin/frankenstein/copy_and_prune_gene_trees.py'
frankenstein_py = '/home/n10461116/git/plover/bin/frankenstein/frankenstein.py'
output_directory = os.path.join('/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Bacilli_confirmation')

rule all:
    input:
        f'{output_directory}/done/frankenstein/frankenstein.done'

checkpoint prepare_genome_list:
    input:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
    output:
        genome_list_folder=directory(f'{output_directory}/frankenstein/genome_lists'),
    params:
        gene_presence_matrix = f'{output_directory}/4_reduce_count_of_genes_for_analysis/final_binary_matrix.csv',
        full_nucleotide_list = f'{output_directory}/nucleotide_list.txt'
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    shell:
        """
        mkdir -p {output.genome_list_folder} && pypy {prepare_genome_list_py} --matrix {params.gene_presence_matrix} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list}
        """

def detect_disjoint_sets(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    disjoint_sets = expand(f'{output_directory}/done/frankenstein/'+'frankenstein_{disjoint_set}.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

rule run_fastani:
    input:
        genome_list=f'{output_directory}/frankenstein/genome_lists/set_'+'{disjoint_set}.txt',
    output:
        mash_output=f'{output_directory}/frankenstein/mash/mash_'+'{disjoint_set}.tsv',
        mash_done = touch(f'{output_directory}/done/frankenstein/mash/mash_'+'{disjoint_set}.done'),
    conda:
        "fastani"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    threads: 10
    shell:
        """
        mkdir -p {output_directory}/frankenstein/mash && fastANI --rl {input.genome_list} --ql {input.genome_list} -t {threads} --output {output.mash_output}
        """

# rule run_mash:
#     input:
#         genome_list=f'{output_directory}/frankenstein/genome_lists/set_'+'{disjoint_set}.txt',
#     output:
#         mash_output=f'{output_directory}/frankenstein/mash/mash_'+'{disjoint_set}.tsv',
#         mash_done = touch(f'{output_directory}/done/frankenstein/mash/mash_'+'{disjoint_set}.done'),
#     conda:
#         "brettmash"
#     resources:
#         runtime = "1d",
#         mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
#     threads: 16
#     shell:
#         """
#         mkdir -p {output_directory}/frankenstein/mash && mash triangle -l {input.genome_list} -p {threads} -E > {output.mash_output} 
#         """

rule cluster_sister_species:
    input:
        mash_done = f'{output_directory}/done/frankenstein/mash/mash_'+'{disjoint_set}.done',
        mash_output = f'{output_directory}/frankenstein/mash/mash_'+'{disjoint_set}.tsv',
    output:
        sister_species_done = touch(f'{output_directory}/done/frankenstein/sister_species/sister_species_'+'{disjoint_set}.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    params:
        genomes = f'{output_directory}/frankenstein/genome_lists/set_'+'{disjoint_set}.txt',
        sister_species=directory(f'{output_directory}/frankenstein/sister_species/sister_species_'+'{disjoint_set}.csv'),
    shell:
        """
        mkdir -p {output_directory}/frankenstein/sister_species && pypy {get_sister_species_py} --mash {input.mash_output} --output {params.sister_species} --genomes {params.genomes} --threshold 0.25
        """

rule add_outgroups:
    input: 
        sister_species_done = f'{output_directory}/done/frankenstein/sister_species/sister_species_'+'{disjoint_set}.done',
    output:
        outgroups_added = touch(f'{output_directory}/done/frankenstein/outgroups/outgroups_added_'+'{disjoint_set}.done'),
        output_clusters = f'{output_directory}/frankenstein/clusters_w_outgroups/clusters_'+'{disjoint_set}.csv',
        output_outgroups = f'{output_directory}/frankenstein/clusters_w_outgroups/outgroups_'+'{disjoint_set}.csv',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 150000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    params:
        matrix = f'{output_directory}/4_reduce_count_of_genes_for_analysis/final_binary_matrix.csv',
        sister_species = f'{output_directory}/frankenstein/sister_species/sister_species_'+'{disjoint_set}.csv',
    shell:
        """
        mkdir -p {output_directory}/frankenstein/clusters_w_outgroups && pypy {add_outgroups_py} --matrix {params.matrix} --clusters {params.sister_species} --output-clusters {output.output_clusters} --output-outgroups {output.output_outgroups}
        """

checkpoint prepare_gene_trees:
    input:
        outgroups_added = f'{output_directory}/done/frankenstein/outgroups/outgroups_added_'+'{disjoint_set}.done',
    output:
        gene_trees_prepared_done = touch(f'{output_directory}/done/frankenstein/gene_trees_prepared/gene_trees_prepared_'+'{disjoint_set}.done'),
        gene_trees_family_folder = directory(f'{output_directory}/frankenstein/cluster_gene_trees/'+'{disjoint_set}'+'/families/'),
    params:
        clusters = f'{output_directory}/frankenstein/clusters_w_outgroups/clusters_'+'{disjoint_set}.csv',
        outgroups = f'{output_directory}/frankenstein/clusters_w_outgroups/outgroups_'+'{disjoint_set}.csv',
        matrix = f'{output_directory}/4_reduce_count_of_genes_for_analysis/final_binary_matrix.csv',
        gene_tree_output_folder = directory(f'{output_directory}/frankenstein/cluster_gene_trees/'+'{disjoint_set}'),
        general_gene_tree_output_folder = directory(f'{output_directory}/frankenstein/cluster_gene_trees/'),
        gene_tree_location = directory(f'{output_directory}/8_gene_trees/'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, 
    shell:
        """
        mkdir -p {params.general_gene_tree_output_folder} && pypy {prepare_gene_trees_py} --matrix {params.matrix} --clusters {params.clusters} --outgroups {params.outgroups} --output {params.gene_tree_output_folder} --genes {params.gene_tree_location}
        """

def detect_family_files(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    checkpoint_output1 = checkpoints.prepare_gene_trees.get(**wildcards).output[1]
    family_files = expand(f'{output_directory}/done/frankenstein/speciesrax/'+'{disjoint_set}'+'/speciesrax_'+'{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output1, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
    return [family_file for family_file in family_files]

rule run_speciesrax:
    input:
        input_family_file = f'{output_directory}/frankenstein/cluster_gene_trees/'+'{disjoint_set}'+'/families/'+'families_{family_file}.txt',
    output:
        speciesrax_done = touch(f'{output_directory}/done/frankenstein/speciesrax/'+'{disjoint_set}'+'/speciesrax_'+'{family_file}.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "1d",
        mem_mb = 350000,
    threads: 20
    params:
        output_speciesrax_folder = directory(f'{output_directory}/frankenstein/speciesrax/'+'{disjoint_set}'+'/{family_file}'),
        general_output_speciesrax_folder = directory(f'{output_directory}/frankenstein/speciesrax'),
    shell:
        """
        mkdir {params.general_output_speciesrax_folder} -p && 
        mkdir {params.general_output_speciesrax_folder}/{wildcards.disjoint_set} -p &&
        mpiexec -np {threads} generax --families {input.input_family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
        """

rule speciesraxes_done:
    input:
       detect_family_files
    output:
        touch(f'{output_directory}/done/frankenstein/speciesrax/'+'{disjoint_set}/speciesrax.done')

rule frankenstein:
    input:
        speciesraxes_done = f'{output_directory}/done/frankenstein/speciesrax/'+'{disjoint_set}/speciesrax.done',
    output:
        touch(f'{output_directory}/done/frankenstein/'+'frankenstein_{disjoint_set}.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000,
    params:
        speciesrax_folder = f'{output_directory}/frankenstein/speciesrax/'+'{disjoint_set}',
        output_frankenstein_folder = f'{output_directory}/frankenstein/final_trees/'+'final_tree_{disjoint_set}.tree',
        general_output_frankenstein_folder = f'{output_directory}/frankenstein/final_trees',
        outgroups = f'{output_directory}/frankenstein/clusters_w_outgroups/outgroups_'+'{disjoint_set}.csv',
        species_clusters = f'{output_directory}/frankenstein/clusters_w_outgroups/clusters_'+'{disjoint_set}.csv',
    shell:
        """
        mkdir -p {params.general_output_frankenstein_folder} && pypy {frankenstein_py} --input {params.speciesrax_folder} --output {params.output_frankenstein_folder} --outgroups {params.outgroups} --clusters {params.species_clusters}
        """

rule cluster_done:
    input:
        detect_disjoint_sets
    output:
        touch(f'{output_directory}/done/frankenstein/frankenstein.done')