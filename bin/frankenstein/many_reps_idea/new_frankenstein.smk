import math
from snakemake.workflow import workflow
import os
import glob

##### TODO: ADD OUGROUP TO CONFIG AND ALLOW FOR, "IF OUTGROUP: OUTGROUP_CMD = F"--OUTGROUP {OUTGROUP}"

prepare_genome_list_py = '/home/n10461116/git/plover/bin/frankenstein/prepare_genome_list.py'
get_sister_species_py = '/home/n10461116/git/plover/bin/frankenstein/many_reps_idea/cluster_sister_sps_and_elect_reps.py'
brettsensus_py = '/home/n10461116/git/plover/bin/frankenstein/many_reps_idea/brettsensus.py'
prepare_gene_trees_py = '/home/n10461116/git/plover/bin/frankenstein/many_reps_idea/copy_and_prune_gene_trees.py'
frankenstein_py = '/home/n10461116/git/plover/bin/frankenstein/many_reps_idea/frankenstein.py'
output_directory = os.path.join('/home/n10461116/work/Brett/4_PositiveControls/Viruses/duplodnaviria/output2')
# output_directory = os.path.join('/home/n10461116/work/Brett/4_PositiveControls/Bacteria/Gammaproteobacteria_confirmation')
#outgroup = ''GCF000510645"
# if outgroup:
#     outgroup_cmd = f"--outgroup {outgroup}"
# else:
outgroup_cmd = ''

rule all:
    input:
        f'{output_directory}/done/frankenstein/frankenstein.done'

checkpoint prepare_genome_list:
    input:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
    output:
        genome_list_folder=directory(f'{output_directory}/frankenstein/genome_lists'),
    params:
        gene_trees_dir = f'{output_directory}/8_gene_trees',
        full_nucleotide_list = f'{output_directory}/nucleotide_list.txt',
        original_matrix = f'{output_directory}/4_reduce_count_of_genes_for_analysis/original_binary_matrix.csv',
        frankenstein_folder = f'{output_directory}/frankenstein',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    log:
        f'{output_directory}/logs/frankenstein/prepare_genome_list.log',
    shell:
        """
        mkdir -p {params.frankenstein_folder}
        mkdir -p {output.genome_list_folder} 
        pypy {prepare_genome_list_py} --gene_trees {params.gene_trees_dir} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list} --frankenstein-folder {params.frankenstein_folder} --original-matrix {params.original_matrix} &> {log}
        """

def detect_disjoint_sets(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    disjoint_sets = expand(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/frankenstein.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

rule cluster_sister_species:
    input:
        f'{output_directory}/frankenstein/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/cluster_sister_species.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    params:
        sister_species = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/all_clusters.csv',
        threshold_analysis = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/threshold_analysis.csv',
        og_matrix = f'{output_directory}/frankenstein/'+'{disjoint_set}/matrices/original.csv',
        similarity_threshold = 1,
        jaccard_output = f'{output_directory}/frankenstein/'+'{disjoint_set}/matrices/jaccard.csv',
        reps_output = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/reps.csv',
        master_tree_species = f'{output_directory}/frankenstein/'+'{disjoint_set}/master_tree_species.txt',
    log:
        f'{output_directory}/logs/frankenstein/'+'{disjoint_set}/sister_species/cluster_sister_species.log',
    threads: 20
    shell:
        """
        mkdir -p {output_directory}/frankenstein/{wildcards.disjoint_set}/sister_species
        pypy {get_sister_species_py} --genomes {input} --threads {threads} --output-clusters {params.sister_species} --output-thresholds {params.threshold_analysis} --matrix {params.og_matrix} --jaccard {params.jaccard_output} --reps {params.reps_output} --master-tree {params.master_tree_species} &> {log}
        """

rule prepare_gene_trees_master:
    input:
        f'{output_directory}/done/frankenstein/'+'{disjoint_set}/cluster_sister_species.done'
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/prepare_master_genes.done'),
    params:
        final_matrix = f'{output_directory}/frankenstein/'+'{disjoint_set}/matrices/final.csv',
        master_tree_species = f'{output_directory}/frankenstein/'+'{disjoint_set}/master_tree_species.txt',
        gene_trees = f'{output_directory}/8_gene_trees',
        gene_trees_frank_type = 'master',
        gene_tree_output_folder = f'{output_directory}/frankenstein/'+'{disjoint_set}/gene_trees/',
        family_output = f'{output_directory}/frankenstein/'+'{disjoint_set}/families',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, 
    shell:
        """
        mkdir -p {params.gene_tree_output_folder}
        mkdir -p {params.family_output}
        pypy {prepare_gene_trees_py} --matrix {params.final_matrix} --species {params.master_tree_species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type}
        """

rule run_speciesrax:
    input:
        f'{output_directory}/done/frankenstein/'+'{disjoint_set}/prepare_master_genes.done'
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/master.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "1d",
        mem_mb = 350000,
    threads: 20
    params:
        true_output_speciesrax_folder = directory(f'{output_directory}/frankenstein/'+'{disjoint_set}/speciesrax/master'),
        general_output_speciesrax_folder = directory(f'{output_directory}/frankenstein/'+'{disjoint_set}/speciesrax'),
        family_file = f'{output_directory}/frankenstein/'+'{disjoint_set}/families/families_master.txt',
    shell:
        """
        mkdir {params.general_output_speciesrax_folder} -p
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.true_output_speciesrax_folder}
        """

rule brettsensus:
    input:
        f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/master.done',
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/brettsensus.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 50000,
    params:
        maximum_sp = 1200,
        sister_species = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/all_clusters.csv',
        reps = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/reps.csv',
        speciesrax_tree = f'{output_directory}/frankenstein/'+'{disjoint_set}/speciesrax/master/species_trees/inferred_species_tree.newick',
        output_clades = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/refined_clades.csv',
        output_tree = f'{output_directory}/frankenstein/'+'{disjoint_set}/master.tree',
    log:
        f'{output_directory}/logs/frankenstein/'+'{disjoint_set}/brettsensus.log',
    shell:
        """
        pypy {brettsensus_py} --maximum {params.maximum_sp} --sisters {params.sister_species} --reps {params.reps} --master {params.speciesrax_tree} --output-clades {params.output_clades} --output-tree {params.output_tree} {outgroup_cmd} &> {log}
        """

checkpoint prepare_gene_trees:
    input:
        f'{output_directory}/done/frankenstein/'+'{disjoint_set}/brettsensus.done',
    output:
        directory(f'{output_directory}/frankenstein/'+'{disjoint_set}/families/subclades'),
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/prepare_subclade_genes.done'),
    params:
        final_matrix = f'{output_directory}/frankenstein/'+'{disjoint_set}/matrices/final.csv',
        gene_trees = f'{output_directory}/8_gene_trees',
        gene_trees_frank_type = 'subclades',
        gene_tree_output_folder = f'{output_directory}/frankenstein/'+'{disjoint_set}/gene_trees/',
        family_output = f'{output_directory}/frankenstein/'+'{disjoint_set}/families/subclades',
        species = f'{output_directory}/frankenstein/'+'{disjoint_set}/sister_species/refined_clades.csv',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000, 
    shell:
        """
        mkdir -p {params.family_output}
        pypy {prepare_gene_trees_py} --matrix {params.final_matrix} --species {params.species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type}
        """

def detect_family_files(wildcards):
    checkpoint_output = checkpoints.prepare_gene_trees.get(**wildcards).output[0]
    checkpoint_output_done = checkpoints.prepare_gene_trees.get(**wildcards).output[1]
    family_files = expand(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
    return [family_file for family_file in family_files]

rule speciesraxes:
    input:
        f"{output_directory}/frankenstein/"+"{disjoint_set}/families/subclades/families_{family_file}.txt",
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/{family_file}.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "2d",
        mem_mb = 350000,
    threads: 20
    params:
        output_speciesrax_folder = directory(f'{output_directory}/frankenstein/'+'{disjoint_set}/speciesrax/{family_file}'),
    shell:
        """
        mpiexec -np {threads} generax --families {input} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
        """

rule speciesraxes_done:
    input:
        detect_family_files,
        f'{output_directory}/done/frankenstein/'+'{disjoint_set}/prepare_subclade_genes.done',
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/speciesrax.done')

rule frankenstein:
    input:
        speciesraxes_done = f'{output_directory}/done/frankenstein/'+'{disjoint_set}/speciesrax/speciesrax.done',
    output:
        touch(f'{output_directory}/done/frankenstein/'+'{disjoint_set}/frankenstein.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = 350000,
    params:
        output_file = f'{output_directory}/frankenstein/'+'{disjoint_set}/final_tree.tree',
        speciesrax_folder = f'{output_directory}/frankenstein/'+'{disjoint_set}/speciesrax/',
        master_tree = f'{output_directory}/frankenstein/'+'{disjoint_set}/master.tree.nwk',
    log:
        f'{output_directory}/logs/frankenstein/'+'{disjoint_set}/frankenstein.log',
    shell:
        """
        pypy {frankenstein_py} --input {params.speciesrax_folder} --master {params.master_tree} --output {params.output_file} &> {log}
        """

rule cluster_done:
    input:
        detect_disjoint_sets
    output:
        touch(f'{output_directory}/done/frankenstein/frankenstein.done')