import math
from snakemake.workflow import workflow
import os
import glob

prepare_genome_list_py = '/home/n10461116/git/plover/bin/frankenstein/prepare_genome_list.py'
get_sister_species_py = '/home/n10461116/git/plover/bin/frankenstein/determine_sister_species_from_mash.py'
output_directory = os.path.join('/home/n10461116/work/Brett/4_PositiveControls/Viruses/Confirmation_Reruns/Outputs/hmm/new_1500_Riboviria')

rule all:
    input:
        f'{output_directory}/done/frankenstein/cluster.done'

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
    disjoint_sets = expand(f"{output_directory}/done/frankenstein/sister_species/sister_species_" + "{disjoint_set}.done", disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

rule run_mash:
    input:
        genome_list=f'{output_directory}/frankenstein/genome_lists/set_'+'{disjoint_set}.txt',
    output:
        mash_output=f'{output_directory}/frankenstein/mash/mash_'+'{disjoint_set}.tsv',
        mash_done = touch(f'{output_directory}/done/frankenstein/mash/mash_'+'{disjoint_set}.done'),
    conda:
        "brettmash"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    threads: 10
    shell:
        """
        mkdir -p {output_directory}/frankenstein/mash && mash triangle -l {input.genome_list} -p {threads} -E -v 0.1 > {output.mash_output}
        """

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
        sister_species=directory(f'{output_directory}/frankenstein/sister_species_'+'{disjoint_set}.csv'),
    shell:
        """
        mkdir -p {output_directory}/frankenstein/sister_species && pypy {get_sister_species_py} --mash {input.mash_output} --output {params.sister_species} --genomes {params.genomes} --threshold 0.3
        """

rule cluster_done:
    input:
        detect_disjoint_sets
    output:
        touch(f'{output_directory}/done/frankenstein/cluster.done')