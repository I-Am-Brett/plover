def detect_brettsensus_families(wildcards):
    # Identify the family files... this will tell snakemake which families to run speciesrax on
    checkpoint_output = checkpoints.brettsensus_families.get(**wildcards).output[0]
    all_clusters = expand(f"{config_output_dir}/cluster_groups/cluster_speciesraxes/" + "{chunk}_copy.done", chunk = glob_wildcards(os.path.join(checkpoint_output, "{chunk}.txt")).chunk)
    all_clusters = [cluster for cluster in all_clusters]
    return all_clusters

rule validate_gene_trees_2:
    input:
        family = f"{config_output_dir}/cluster_groups/families/chunks/" + "{chunk}.txt"
    output:
        gene_tree_v2_done = touch(os.path.join(config_output_dir, "cluster_groups", "families", "chunks_validated", "{chunk}_validation.done"))
    conda:
        "ape_r"
    params:
        tree_files = os.path.join(config_output_dir, "cluster_groups", "gene_trees"),
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/13_validate_gene_trees_'+'{chunk}.txt'
    threads: 1
    resources:
        mem_mb = 4000
    shell:
        """
        mkdir -p {config_output_dir}/cluster_groups/families/chunks_validated
        cat {config_output_dir}/cluster_groups/families/chunks/{wildcards.chunk}.txt | sed 's/family_/subset_/g' | parallel -j1 Rscript {validate_trees_r} --tree-files {params.tree_files}/{{}}.R
        """

rule cluster_speciesrax:
    input:
        family = f"{config_output_dir}/cluster_groups/families/chunks/" + "{chunk}.txt",
        gene_tree_v2_done = os.path.join(config_output_dir, "cluster_groups", "families", "chunks_validated", "{chunk}_validation.done"),
    output:
        speciesrax_done = touch(os.path.join(config_output_dir, "cluster_groups", "cluster_speciesraxes", "{chunk}.done"))
    conda:
        "generax-v2.0.4"
    params:
        speciesrax_dir = os.path.join(config_output_dir, "cluster_groups", "cluster_speciesraxes"),
        family_dir = os.path.join(config_output_dir, "cluster_groups", "families"),
    threads: 4
    resources:
        mem_mb = 16000,
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/14_cluster_speciesrax_'+'{chunk}.txt'
    shell:
        """
        mkdir -p {params.speciesrax_dir} && cat "{config_output_dir}/cluster_groups/families/chunks/{wildcards.chunk}.txt" | parallel -j1 mpiexec -np {threads} generax --families {params.family_dir}/{{}}.txt --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.speciesrax_dir}/{{}}
        """

rule copy_cluster_speciesraxes:
    input:
        speciesrax_done = os.path.join(config_output_dir, "cluster_groups", "cluster_speciesraxes", "{chunk}.done")
    output:
        copy_done = touch(os.path.join(config_output_dir, "cluster_groups", "cluster_speciesraxes", "{chunk}_copy.done"))
    params:
        species_trees_dir = os.path.join(config_output_dir, "cluster_groups", "cluster_trees"),
        speciesrax_dir = os.path.join(config_output_dir, "cluster_groups", "cluster_speciesraxes"),
    conda:
        "generax-v2.0.4"
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/15_copy_cluster_speciesraxes_'+'{chunk}.txt'
    threads: 1
    resources:
        mem_mb = 4000
    shell:
        """
        mkdir -p {params.species_trees_dir} && cat "{config_output_dir}/cluster_groups/families/chunks/{wildcards.chunk}.txt" | parallel -j1 cp {params.speciesrax_dir}/{{}}/species_trees/inferred_species_tree.newick {params.species_trees_dir}/{{}}.nwk
        """

rule cluster_speciesrax_done:
    input:
        detect_brettsensus_families
    output:
        touch(os.path.join(config_output_dir, "cluster_groups", "cluster_trees.done"))

rule speciesrax_cleanup_2:
    input:
        speciesrax_done = os.path.join(config_output_dir, "cluster_groups", "cluster_trees.done")
    output:
        touch(os.path.join(config_output_dir, "cluster_groups", "cluster_trees_cleanup.done"))
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 4000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/16_speciesrax_cleanup.txt'
    shell:
        "pypy {cleanup_speciesrax_py} --folder {config_output_dir}/cluster_groups --type cluster"

rule frankenstein:
    input:
        cluster_speciesrax_done = os.path.join(config_output_dir, "cluster_groups", "cluster_trees_cleanup.done"),
    output:
        os.path.join(config_output_dir, "grafted_frankenstein.tree")
    params:
        cluster_trees = os.path.join(config_output_dir, "cluster_groups", "cluster_trees"),
        cluster_file = os.path.join(config_output_dir, "clusters.csv"),
        outgroup_file = os.path.join(config_output_dir, "outgroups.csv")
    conda:
        "pypy"
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/17_frankenstein.txt'
    threads: 1
    resources:
        mem_mb = 8000
    shell:
        "pypy {frankenstein_py} --trees {params.cluster_trees} --clusters {params.cluster_file} --output {config_output_dir} --outgroups {params.outgroup_file}"