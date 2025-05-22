import math
from snakemake.workflow import workflow
import os
import glob

##### TODO: ADD OUGROUP TO CONFIG AND ALLOW FOR, "IF OUTGROUP: OUTGROUP_CMD = F"--OUTGROUP {OUTGROUP}"
prepare_genome_list_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_disjoint_species.py')
get_sister_species_py = os.path.join(snakemake_dir, 'species_tree_generation', 'cluster_sister_species.py')
identify_subclades_py = os.path.join(snakemake_dir, 'species_tree_generation', 'identify_subclades.py')
prepare_gene_trees_py = os.path.join(snakemake_dir, 'species_tree_generation', 'copy_and_prune_gene_trees.py')
frankenstein_py = os.path.join(snakemake_dir, 'species_tree_generation', 'combine_subclades.py')
monophyletic_tester = f'{snakemake_dir}/species_tree_generation/monophyletic_tester.py'

checkpoint prepare_genome_list:
    input:
        gene_trees_cleaned = f'{done_dir}/9_all_gene_trees_compressed.done',
        chosen_paths=f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset'
    output:
        genome_list_folder=directory(f'{output_directory}/10_species_tree_generation/genome_lists'),
        done_file=touch(f'{done_dir}/10_species_tree_generation/prepare_genome_list.done'),
    params:
        gene_trees_file = f'{output_directory}/9_gene_trees_clean/contrees.txt',
        gene_trees_names = f'{output_directory}/9_gene_trees_clean/contrees_id.txt',
        full_nucleotide_list = f'{output_directory}/nucleotide_list.txt',
        original_matrix = f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv',
        frankenstein_folder = f'{output_directory}/10_species_tree_generation',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 20, 4000),
    log:
        f"{log_dir}/10_species_tree_generation/prepare_genome_list.log"
    threads: 1
    shell:
        """
        mkdir -p {params.frankenstein_folder}
        mkdir -p {output.genome_list_folder}
        pypy {prepare_genome_list_py} --gene-trees {params.gene_trees_file} --gene-names {params.gene_trees_names} --output {output.genome_list_folder} --nucleotide-list {params.full_nucleotide_list} --frankenstein-folder {params.frankenstein_folder} --original-matrix {params.original_matrix} &> {log}
        """

def detect_disjoint_sets(wildcards):
    checkpoint_output = checkpoints.prepare_genome_list.get(**wildcards).output[0]
    disjoint_sets = expand(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done', disjoint_set = glob_wildcards(os.path.join(checkpoint_output, "set_{disjoint_set}.txt")).disjoint_set)
    return [disjoint_set for disjoint_set in disjoint_sets]

rule cluster_sister_species:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000),
    params:
        sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/all_clusters.csv',
        threshold_analysis = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/threshold_analysis.csv',
        og_matrix = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/matrices/original.csv',
        jaccard_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/matrices/jaccard.csv',
        reps_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/reps.csv',
        master_tree_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master_tree_species.txt',
        sister_species_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/sister_species/cluster_sister_species.log',
    threads: 4
    shell:
        """
        mkdir -p {params.sister_species_dir}
        pypy {get_sister_species_py} --genomes {input} --threads {threads} --output-clusters {params.sister_species} --output-thresholds {params.threshold_analysis} --matrix {params.og_matrix} --jaccard {params.jaccard_output} --reps {params.reps_output} --master-tree {params.master_tree_species} &> {log}
        """

rule prepare_gene_trees_master:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_master_genes.done'),
    params:
        final_matrix = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/matrices/final.csv',
        master_tree_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master_tree_species.txt',
        gene_trees = f'{output_directory}/8_gene_trees',
        gene_trees_frank_type = 'master',
        gene_tree_output_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees/',
        family_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000), 
    shell:
        """
        mkdir -p {params.gene_tree_output_folder}
        mkdir -p {params.family_output}
        pypy {prepare_gene_trees_py} --matrix {params.final_matrix} --species {params.master_tree_species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type}
        """

rule run_speciesrax:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_master_genes.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 16000),
    threads: 1
    params:
        true_output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master'),
        general_output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_master.txt',
    shell:
        """
        mkdir {params.general_output_speciesrax_folder} -p
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.true_output_speciesrax_folder}
        """

rule identify_subclades:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000),
    params:
        maximum_sp = 1200,
        sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/all_clusters.csv',
        reps = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/reps.csv',
        speciesrax_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/master/species_trees/inferred_species_tree.newick',
        output_clades = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/refined_clades.csv',
        output_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master.tree',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.log',
    shell:
        """
        pypy {identify_subclades_py} --maximum {params.maximum_sp} --sisters {params.sister_species} --reps {params.reps} --master {params.speciesrax_tree} --output-clades {params.output_clades} --output-tree {params.output_tree} {outgroup_cmd} &> {log}
        """

checkpoint prepare_gene_trees:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done',
    output:
        directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades'),
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_genes.done'),
    params:
        final_matrix = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/matrices/final.csv',
        gene_trees = f'{output_directory}/8_gene_trees',
        gene_trees_frank_type = 'subclades',
        gene_tree_output_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_trees/',
        family_output = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades',
        species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/refined_clades.csv',
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000), 
    shell:
        """
        mkdir -p {params.family_output}
        pypy {prepare_gene_trees_py} --matrix {params.final_matrix} --species {params.species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type}
        """

def detect_family_files(wildcards):
    checkpoint_output = checkpoints.prepare_gene_trees.get(**wildcards).output[0]
    checkpoint_output_done = checkpoints.prepare_gene_trees.get(**wildcards).output[1]
    family_files = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
    return [family_file for family_file in family_files]

rule speciesraxes:
    input:
        f"{output_directory}/10_species_tree_generation/"+"{disjoint_set}/families/subclades/families_{family_file}.txt",
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}.done'),
    conda:
        "generax-v2.0.4"
    resources:
        runtime = "2d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000), 
    threads: 1
    params:
        output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}'),
    shell:
        """
        mpiexec -np {threads} generax --families {input} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
        """

rule speciesraxes_done:
    input:
        detect_family_files,
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_genes.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/speciesrax.done')

rule combine_subclades:
    input:
        speciesraxes_done = f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/speciesrax.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done'),
    conda:
        "pypy"
    resources:
        runtime = "1d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 150, 4000), 
    params:
        output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/frankenstein_tree.tree',
        speciesrax_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/',
        master_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/master.tree.nwk',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.log',
    shell:
        """
        pypy {frankenstein_py} --input {params.speciesrax_folder} --master {params.master_tree} --output {params.output_file} &> {log}
        """

rule prepare_families_file_for_final_support:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/families_file_for_final_support.done'),
    params:
        gene_trees_folder = f'{output_directory}/8_gene_trees',
        output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_for_final_support.txt',
    resources:
        runtime = "2d",
        mem_mb = lambda wildcards, input: get_mem_mb_crawler(wildcards, input, f'{output_directory}/8_gene_trees', '.contree', 150, 4000),
    run:
        # Create the families file.

        # Loop through the gene trees folder
        gene_paths = []
        for root, dirs, files in os.walk(os.path.join(params.gene_trees_folder)):
            for file in files:
                if file.endswith(".contree"):
                    gene_paths.append(os.path.join(root, file))

        # Write the families file
        with open(os.path.join(params.output_file), 'w') as fam_file:
            fam_file.write(f"[FAMILIES]\n")
            # Loop through each gene tree
            for i, file in enumerate(gene_paths):
                fam_file.write(f"- family_"+str(i)+"\n")
                fam_file.write(f"starting_gene_tree = "+file+"\n")

rule provide_support_values:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/families_file_for_final_support.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/support_values.done'),
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support',
        frankenstein_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/frankenstein_tree.tree',
        families_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_for_final_support.txt',
    shell:
        """
        generax --families {params.families_file} --strategy SKIP --si-strategy EVAL --species-tree {params.frankenstein_tree} --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder} 
        """

rule copy_species_tree:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/support_values.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/species_tree_copied.done'),
        final_tree = f'{output_directory}/final_species_trees/'+'plover_species_tree_{disjoint_set}.nwk',
    params:
        species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support/species_trees/species_tree_quartet_support.newick',
        output_folder = f'{output_directory}/final_species_trees/',
    shell:
        """
        mkdir -p {params.output_folder}
        cp {params.species_tree} {output.final_tree}
        """

rule test_known_taxonomy:
    input:
        species_tree = f'{output_directory}/final_species_trees/'+'plover_species_tree_{disjoint_set}.nwk',
        taxonomy = {taxonomies}
    output:
        touch(f'{done_dir}/11_monophyletic_test/'+'{disjoint_set}.done')
    conda:
        f"{snakemake_envs}/monophyletic_tester.yml"
    params:
        mono_output = f'{output_directory}/11_monophyletic_test/'+'disjoint_set_{disjoint_set}/',
    shell:
        'mkdir -p {params.mono_output} && python {monophyletic_tester} --tree {input.species_tree} --tax {input.taxonomy} --output {params.mono_output}/monophyleticity_test.tsv'

rule cluster_done:
    input:
        detect_disjoint_sets
    output:
        touch(f'{done_dir}/12_plover.done')

