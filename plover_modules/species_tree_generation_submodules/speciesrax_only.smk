from snakemake.workflow import workflow

# SpeciesRax is the only MPI step. The launcher is configurable because sites differ:
# `mpiexec -np N` works on a single node, while SLURM sites with tight MPI integration
# usually want `srun -n N`. An empty mpi_launcher runs generax with no launcher at all.
speciesrax_threads = min(32, max_cpus)
mpi_prefix = f"{mpi_launcher} {speciesrax_threads}" if mpi_launcher else ""

rule ony_speciesrax_prepare_gene_trees:
    input:
        f'{output_directory}/10_species_tree_generation/genome_lists/'+'set_{disjoint_set}.txt',
    output:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
        speciesrax_families_done = touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/small_speciesrax_families.done'),
    params:
        gene_tree_names = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/gene_names.txt',
        gene_trees_dir = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/genes',
        gene_trees_dir_full = f'{output_directory}/8_gene_trees',
    threads: 1,
    benchmark:
        f'{benchmarks_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.txt'
    resources:
        runtime = 480,
    run:
        # Read the gene tree names
        with open(params.gene_tree_names, 'r') as f:
            gene_tree_names = f.read().strip().split('\n')
        gene_tree_names = [name.split('.')[0] for name in gene_tree_names]
        
        # Map the gene tree names to their corresponding paths
        # gene tree paths are in the format: {params.gene_trees_dir}/{first 2 characters of gene tree name}/{3rd and 4th characters of gene tree name}/{gene tree name}.treefile where genes that are not enough characters are in the format: {params.gene_trees_dir}/{gene tree name}.contree or {params.gene_trees_dir}/{first 2 characters of gene tree name}/{gene tree name}.contree
        gene_tree_paths = []
        for gene_tree_name in gene_tree_names:
            if len(gene_tree_name) >= 4:
                path = f"{params.gene_trees_dir_full}/{gene_tree_name[:2]}/{gene_tree_name[2:4]}/{gene_tree_name}.treefile"
            elif len(gene_tree_name) == 2 or len(gene_tree_name) == 3:
                path = f"{params.gene_trees_dir_full}/{gene_tree_name[:2]}/{gene_tree_name}.treefile"
            elif len(gene_tree_name) == 1:
                path = f"{params.gene_trees_dir_full}/{gene_tree_name}.treefile"
            gene_tree_paths.append(path)
        
        with open(output.speciesrax_families, 'w') as f:
            f.write("[FAMILIES]\n")
            for i, gene_tree_path in enumerate(gene_tree_paths):
                f.write(f"- family_{str(i)}\n")
                f.write(f"starting_gene_tree = {gene_tree_path}\n")

rule only_speciesrax_run_speciesrax:
    input:
        speciesrax_families = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
        speciesrax_families_done = f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/small_speciesrax_families.done',
    output:
        touch(f'{done_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.done'),
    conda:
        f"{snakemake_envs}/generax-v2.0.4.yml"
    params:
        speciesrax_folder = directory(f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax'),
        family_file = f'{output_directory}/10_species_tree_generation/'+'{disjoint_set}/speciesrax_families.txt',
    resources:
        runtime = 2880,
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/4_reduce_gene_families/original_binary_matrix.csv', 500, 32000),
    benchmark:
        f'{benchmarks_dir}/10_species_tree_generation/'+'{disjoint_set}/only_speciesrax.txt'
    threads: speciesrax_threads
    shell:
        """
        {mpi_prefix} generax --families {params.family_file} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --si-quartet-support --prefix {params.speciesrax_folder} --si-estimate-bl --si-spr-radius 4	
        """ 