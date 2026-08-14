rule cluster_sister_species:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/cluster_sister_species.done'),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "8h",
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
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "8h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 20, 4000), 
    threads: 1,
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_backbone_tree_genes.log',
    shell:
        """
        mkdir -p {params.gene_tree_output_dir}
        mkdir -p {params.family_output_dir}
        python {prepare_gene_trees_py} --clusters {params.backbone_species} --output-families {params.family_output_dir} --output-genes {params.gene_tree_output_dir} --genes {params.genes_file} --type {params.gene_preparation_type} --genes-key {params.genes_names} --species {params.species} &> {log}
        """

rule run_speciesrax_backbone:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_genes/backbone.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone.done'),
    conda:
        f"{snakemake_envs}/generax-v2.0.4.yml"
    resources:
        runtime = "48h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 450, 16000),
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_backbone.txt',
    threads: min(32, max_cpus)
    shell:
        """
        mkdir -p {params.speciesrax_folder}
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.speciesrax_folder} --si-estimate-bl
        """

rule speciesrax_backbone_root:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/backbone.done'),
    conda:
        "Plover"
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/backbone.log',
    params:
        root_output_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/rooting/backbone',
        root_species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/backbone/species_trees/inferred_species_tree.newick',
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/families_backbone.txt',
    shell:
        """
        mkdir -p {params.root_output_dir}
        snakemake -s /home/n10461116/git/plover/testing/rooting.smk --config species_tree={params.root_species_tree}/ root_output_directory={params.root_output_dir} family_file={params.family_file} --profile aqua --use-conda --conda-prefix {workflow.basedir}/conda_envs --rerun-triggers mtime
        """

rule identify_subclades:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/backbone.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/identify_subclades.done'),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "2h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    params:
        maximum_sp = 600,
        sister_species = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/sister_species_clusters.csv',
        reps = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/sister_species_representatives.csv',
        speciesrax_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/rooting/backbone/rooted.tree',
        output_clades = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/sister_species/tree_subclades.csv',
        output_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/backbone.tree',
        gene_trees = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        gene_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        genome_list = f'{output_directory}/10_species_tree_generation/genome_lists/set_'+'{disjoint_set}.txt',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/genome_list.txt',
    shell:
        """
        python {identify_subclades_py} --gene-trees {params.gene_trees} --gene-names {params.gene_names} --genome-list {params.genome_list} --maximum {params.maximum_sp} --sisters {params.sister_species} --reps {params.reps} --backbone {params.speciesrax_tree} --output-clades {params.output_clades} --output-tree {params.output_tree} &> {log}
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
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "8h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 20, 4000),
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_subclade_gene_trees.log',
    shell:
        """
        mkdir -p {params.family_output}
        python {prepare_gene_trees_py} --clusters {params.clusters_file} --species {params.species} --output-families {params.family_output} --output-genes {params.gene_tree_output_folder} --genes {params.gene_trees} --type {params.gene_trees_frank_type} --genes-key {params.gene_trees_names} &> {log}
        """

def detect_subclade_family_files(wildcards):
    checkpoint_output = checkpoints.prepare_subclade_gene_trees.get(**wildcards).output[0]
    family_files = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/subclades_{family_file}.done', family_file = glob_wildcards(os.path.join(checkpoint_output, "families_{family_file}.txt")).family_file, disjoint_set = wildcards.disjoint_set)
    return [family_file for family_file in family_files]

rule speciesrax_subclades:
    input:
        f"{output_directory}/10_species_tree_generation/"+"{disjoint_set}/families/subclades/families_{family_file}.txt",
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/subclades_{family_file}.done'),
    conda:
        f"{snakemake_envs}/generax-v2.0.4.yml"
    resources:
        runtime = "12h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 85, 4000),
    threads: min(32, max_cpus)
    params:
        output_speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}'),
    shell:
        """
        mpiexec -np {threads} generax --families {input} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.output_speciesrax_folder}
        """

rule speciesrax_subclades_root:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/subclades_{family_file}.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/subclades_{family_file}.done'),
    conda:
        "Plover"
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/rooting/{family_file}.log',
    params:
        root_output_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/rooting/{family_file}',
        root_species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/{family_file}/species_trees/inferred_species_tree.newick',
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/subclades/families_{family_file}.txt',
    shell:
        """
        #wabfkehfkadh
        #mkdir -p {params.root_output_dir}
        #snakemake -s /home/n10461116/git/plover/testing/rooting.smk --config species_tree={params.root_species_tree}/ root_output_directory={params.root_output_dir} family_file={params.family_file} --profile aqua --use-conda --conda-prefix {workflow.basedir}/conda_envs --rerun-triggers mtime --unlock
        #snakemake -s /home/n10461116/git/plover/testing/rooting.smk --config species_tree={params.root_species_tree}/ root_output_directory={params.root_output_dir} family_file={params.family_file} --profile aqua --use-conda --conda-prefix {workflow.basedir}/conda_envs --rerun-triggers mtime &> {log}
        """

rule speciesrax_subclades_done:
    input:
        detect_subclade_family_files,
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/all_speciesrax.done')

rule combine_subclades:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/all_speciesrax.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.done'),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    resources:
        runtime = "2h",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 10, 4000),
    params:
        output_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/final_species_tree.nwk',
        species_tree_folder = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/rooting/',
        tree_backbone = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/backbone.tree',
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/combine_subclades.log',
    shell:
        """
        python {frankenstein_py} --input {params.species_tree_folder} --backbone {params.tree_backbone} --output {params.output_file} &> {log}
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
        f"{snakemake_envs}/generax-v2.0.4.yml"
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax/final_tree_with_support'),
        final_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/final_species_tree.nwk',
        families_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/families/final_families.txt',
    resources:
        runtime = "2d",
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 350, 16000),
    threads: min(32, max_cpus)
    shell:
        """
        mpiexec -np {threads} generax --families {params.families_file} --strategy SKIP --si-strategy EVAL --species-tree {params.final_tree} --rec-model UndatedDTL --per-family-rates --si-estimate-bl --prefix {params.speciesrax_folder}
        """