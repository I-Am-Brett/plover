rule subset_groups:
    input:
        disjoint_csv = os.path.join(config_output_dir, "aai", "disjoint.tsv"),
        groups_csv = os.path.join(config_output_dir, "species_groups.csv"),
    output:
        subsets_csv = os.path.join(config_output_dir, "species_subsets.csv")
    conda:
        "pypy"
    threads: 1
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/5_subset_groups.txt'
    shell:
        "pypy {subset_groups_py} --input {input.groups_csv} --output {config_output_dir} --coverage 2 --max 100 --disjoints {input.disjoint_csv}"

checkpoint prepare_families:
    input:
        subsets_csv = os.path.join(config_output_dir, "species_subsets.csv")
    output:
        families_chunk_dir = directory(os.path.join(config_output_dir, "subset_groups", "families", "chunks"))
    conda:
        "pypy"
    params:
        family_output_dir = os.path.join(config_output_dir, "subset_groups")
    threads: 5
    resources:
        mem_mb = 20000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/6_prepare_families.txt'
    shell:
        "pypy {prepare_families_py} --input {input.subsets_csv} --output {params.family_output_dir} --matrix {config_input_matrix} --gene-trees {config_genes_dir} --threads {threads}"

def detect_groups(wildcards):
    # Identify the family files... this will tell snakemake which families to run speciesrax on
    checkpoint_output = checkpoints.prepare_families.get(**wildcards).output[0]
    all_families = expand(f"{config_output_dir}/subset_groups/speciesraxes/" + "{chunk}_copy.done", chunk = glob_wildcards(os.path.join(checkpoint_output, "{chunk}.txt")).chunk)
    all_families = [family for family in all_families]
    return all_families

rule validate_gene_trees_1:
    input:
        family = f"{config_output_dir}/subset_groups/families/chunks/" + "{chunk}.txt"
    output:
        gene_tree_v1_done = touch(os.path.join(config_output_dir, "subset_groups", "families", "chunks_validated", "{chunk}_validation.done"))
    conda:
        "ape_r"
    params:
        tree_files = os.path.join(config_output_dir, "subset_groups", "gene_trees"),
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/7_validate_gene_trees_'+'{chunk}.txt'
    threads: 1
    resources:
        mem_mb = 4000
    shell:
        """
        mkdir -p {config_output_dir}/subset_groups/families/chunks_validated
        cat {config_output_dir}/subset_groups/families/chunks/{wildcards.chunk}.txt | sed 's/family_/subset_/g' | parallel -j1 Rscript {validate_trees_r} --tree-files {params.tree_files}/{{}}.R
        """

rule speciesrax:
    input:
        gene_tree_v1_done = os.path.join(config_output_dir, "subset_groups", "families", "chunks_validated", "{chunk}_validation.done"),
        family = f"{config_output_dir}/subset_groups/families/chunks/" + "{chunk}.txt",
    output:
        speciesrax_done = touch(os.path.join(config_output_dir, "subset_groups", "speciesraxes", "{chunk}.done"))
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_dir = os.path.join(config_output_dir, "subset_groups", "speciesraxes"),
        family_dir = os.path.join(config_output_dir, "subset_groups", "families"),
    threads: 64
    resources:
        mem_mb = 500000,
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/8_speciesrax_'+'{chunk}.txt'
    shell:
        """
        mkdir -p {params.speciesrax_dir} && cat {config_output_dir}/subset_groups/families/chunks/{wildcards.chunk}.txt | parallel -j1 mpiexec -np {threads} generax --families {params.family_dir}/{{}}.txt --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.speciesrax_dir}/{{}}
        """

rule copy_speciesraxes:
    input:
        speciesrax_done = os.path.join(config_output_dir, "subset_groups", "speciesraxes", "{chunk}.done")
    output:
        copy_done = touch(os.path.join(config_output_dir, "subset_groups", "speciesraxes", "{chunk}_copy.done"))
    params:
        species_trees_dir = os.path.join(config_output_dir, "subset_groups", "species_trees"),
        speciesrax_dir = os.path.join(config_output_dir, "subset_groups", "speciesraxes"),
    conda:
        "generax-v2.0.4"
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/9_copy_speciesraxes_'+'{chunk}.txt'
    threads: 1
    resources:
        mem_mb = 4000
    shell:
        """
        mkdir -p {params.species_trees_dir} && cat "{config_output_dir}/subset_groups/families/chunks/{wildcards.chunk}.txt" | parallel -j1 cp {params.speciesrax_dir}/{{}}/species_trees/inferred_species_tree.newick {params.species_trees_dir}/{{}}.nwk
        """

rule speciesrax_done:
    input:
        detect_groups
    output:
        touch(os.path.join(config_output_dir, "subset_groups", "species_trees.done"))

rule speciesrax_cleanup_1:
    input:
        speciesrax_done = os.path.join(config_output_dir, "subset_groups", "species_trees.done")
    output:
        touch(os.path.join(config_output_dir, "subset_groups", "species_trees_cleanup.done"))
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 4000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/10_speciesrax_cleanup.txt'
    shell:
        "pypy {cleanup_speciesrax_py} --folder {config_output_dir}/subset_groups --type subset"

rule brettsensus:
    input:
        speciesrax_done = os.path.join(config_output_dir, "subset_groups", "species_trees_cleanup.done"),
        subsets_csv = os.path.join(config_output_dir, "species_subsets.csv"),
    output:
        clusters_csv = os.path.join(config_output_dir, "clusters.csv")
    conda:
        "RustyPy"
    params:
        species_trees_dir = os.path.join(config_output_dir, "subset_groups", "species_trees")
    threads: 1
    resources:
        mem_mb = 16000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/11_brettsensus.txt'
    shell:
        "pypy {brettsensus_py} --input {input.subsets_csv} --output {config_output_dir} --trees {params.species_trees_dir} --matrix {config_input_matrix} --iterations 3"

checkpoint brettsensus_families:
    input:
        clusters_csv = os.path.join(config_output_dir, "clusters.csv")
    output:
        families_dir = directory(os.path.join(config_output_dir, "cluster_groups", "families", "chunks"))
    conda:
        "pypy"
    params:
        family_output_dir = os.path.join(config_output_dir, "cluster_groups")
    threads: 5
    resources:
        mem_mb = 20000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/12_brettsensus_families.txt'
    shell:
        "pypy {prepare_families_py} --input {input.clusters_csv} --output {params.family_output_dir} --matrix {config_input_matrix} --gene-trees {config_genes_dir} --threads {threads}"