from snakemake.workflow import workflow

checkpoint prepare_taxa_sampling_speciesrax_only:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        output_directory = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/'),
        done_file = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_taxa_sampling_small.done'),
    params:
        genes = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/all_gene_trees.txt',
        species_tree_type = 'speciesrax_only',
        gene_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        rogue_sampling_param = rogue_sampling,
    conda: 
        "pypy"
    resources:
        runtime = "8h",
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/prepare_taxa_sampling.log',
    shell:
        """
        mkdir -p {output.output_directory}
        pypy {taxa_sampling_py} --input {input} --output {output.output_directory} --perform-sampling {params.rogue_sampling_param} --genes {params.genes} --species-tree-type {params.species_tree_type} --gene-names {params.gene_names} 2> {log}
        """

def detect_taxa_sampling_speciesrax_only(wildcards):
    checkpoint_output = checkpoints.prepare_taxa_sampling_speciesrax_only.get(**wildcards).output[0]
    taxa_sampling_iterations = expand(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/only_speciesrax.done', iteration = glob_wildcards(os.path.join(checkpoint_output, "{iteration}/genome_list.txt")).iteration, disjoint_set = wildcards.disjoint_set)
    return [taxa_sample for taxa_sample in taxa_sampling_iterations]

rule ony_speciesrax_prepare_gene_trees:
    input:
        f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/genome_list.txt',
    output:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax_families.txt',
        speciesrax_families_done = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax_families.done'),
    params:
        gene_tree_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        gene_trees_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/genes',
        gene_trees_dir_full = f'{output_directory}/8_gene_trees',
    threads: 1,
    resources:
        runtime = "8h",
    run:
        # Read the gene tree names
        with open(params.gene_tree_names, 'r') as f:
            gene_tree_names = f.read().strip().split('\n')
        gene_tree_names = [name.split('.')[0] for name in gene_tree_names]
        
        # Map the gene tree names to their corresponding paths
        # gene tree paths are in the format: {params.gene_trees_dir}/{first 2 characters of gene tree name}/{3rd and 4th characters of gene tree name}/{gene tree name}.contree where genes that are not enough characters are in the format: {params.gene_trees_dir}/{gene tree name}.contree or {params.gene_trees_dir}/{first 2 characters of gene tree name}/{gene tree name}.contree
        gene_tree_paths = []
        if wildcards.iteration == 'full':
            for gene_tree_name in gene_tree_names:
                if len(gene_tree_name) >= 4:
                    path = f"{params.gene_trees_dir_full}/{gene_tree_name[:2]}/{gene_tree_name[2:4]}/{gene_tree_name}.contree"
                elif len(gene_tree_name) == 2 or len(gene_tree_name) == 3:
                    path = f"{params.gene_trees_dir_full}/{gene_tree_name[:2]}/{gene_tree_name}.contree"
                elif len(gene_tree_name) == 1:
                    path = f"{params.gene_trees_dir_full}/{gene_tree_name}.contree"
                gene_tree_paths.append(path)
        else:
            for gene_tree_name in gene_tree_names:
                gene_tree_paths.append(f"{params.gene_trees_dir}/{gene_tree_name}.tree")
        
        with open(output.speciesrax_families, 'w') as f:
            f.write("[FAMILIES]\n")
            for i, gene_tree_path in enumerate(gene_tree_paths):
                f.write(f"- family_{str(i)}\n")
                f.write(f"starting_gene_tree = {gene_tree_path}\n")

rule only_speciesrax_run_speciesrax:
    input:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax_families.txt',
        speciesrax_families_done = f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax_families.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/only_speciesrax.done'),
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/{iteration}/speciesrax_families.txt',
        gpus = 1 if use_gpus else 0,
    resources:
        runtime = "8h",
        mem_mb = 500000,
        gpus = 1 if use_gpus else 0,
    threads: 12
    shell:
        """
        mpiexec -np {threads} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder} --si-estimate-bl	
        """

rule taxa_sampling_helper:
    input:
        detect_taxa_sampling_speciesrax_only,
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/prepare_taxa_sampling_small.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small.done'),    

rule speciesrax_only_rooting:
    input:
        f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small.done'
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_only_rooting.done'),
    conda:
        "Plover"
    log:
        f'{log_dir}/10_species_tree_generation/'+'{disjoint_set}_speciesrax_only_rooting.log',
    params:
        root_output_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/full/rooting',
        root_species_tree = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/full/speciesrax/species_trees/inferred_species_tree.newick',
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/taxa_sampling_small/full/speciesrax_families.txt',
    shell:
        """
        mkdir -p {params.root_output_dir}
        snakemake -s /home/n10461116/git/plover/testing/rooting.smk --config species_tree={params.root_species_tree}/ root_output_directory={params.root_output_dir} family_file={params.family_file} --profile aqua --use-conda --conda-prefix {workflow.basedir}/conda_envs --rerun-triggers mtime --nolock
        """