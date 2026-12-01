subset_clusters = f'{snakemake_dir}/gene_cluster_reduction/subset_clusters.py'
explode_chosen_genes = f'{snakemake_dir}/gene_cluster_reduction/explode_chosen_genes.py'
#filter_orfs_py = f'{snakemake_dir}/gene_cluster_reduction/overlapping_orfs.py'

rule reduce_cluster_count_choosing:
    input:
        plm_done = f"{done_dir}/3_final_homolog_clusters.done",
    output:
        chosen_paths=f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset',
        done=touch(f"{done_dir}/4_reduce_gene_families.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f'{log_dir}/4_reduce_gene_families.log'
    resources:
        runtime = 480,
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/3_final_homolog_clusters.tsv', 10000, 16000), 
    threads:
        1
    params:
        cluster_file = f'{output_directory}/3_final_homolog_clusters.tsv',
        min_genes = min_genes,
        rusage = f'{benchmarks_dir}/4_reduce_gene_families.rusage',
    benchmark:
        f'{benchmarks_dir}/4_reduce_gene_families.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {subset_clusters} --cluster-file {params.cluster_file} --min-covers {params.min_genes} --output-directory {output_directory} --multi-copy {multi_copy_genes} 2> {log}
        """

rule explode_chosen_genes:
    input:
        chosen_paths=f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset',
        done=f"{done_dir}/4_reduce_gene_families.done",
    output:
        done=touch(f'{done_dir}/5_chosen_shared_genes/exploded.done'),
        cluster_dir = directory(f'{output_directory}/5_chosen_shared_genes/clusters'),
    params:
        proteomes = f"{output_directory}/1_proteomes.fasta",
        clusters = f"{output_directory}/3_final_homolog_clusters.tsv",
        rusage = f'{benchmarks_dir}/5_explode_chosen_genes.rusage',
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f'{log_dir}/5_chosen_shared_genes/explode.log'
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f"{output_directory}/1_proteomes.fasta", 16, 4000),
        runtime = 240,
    benchmark:
        f'{benchmarks_dir}/5_explode_chosen_genes.txt'
    shell:
        """
        rm -f {params.rusage}
        mkdir -p {output.cluster_dir}
        {timed} {params.rusage} python {explode_chosen_genes} --input {input.chosen_paths} --output {output.cluster_dir} --proteome {params.proteomes} --clusters {params.clusters} &> {log} 
        """

rule make_gene_cluster_reduction_chunks:
    input:
        clusters_dir = f'{output_directory}/5_chosen_shared_genes/clusters',
        done = f"{done_dir}/5_chosen_shared_genes/exploded.done",
    output:
        gene_cluster_reduction_chunks = expand(f"{output_directory}/5_chosen_shared_genes/chunks/chunk_{{n}}.txt", n=range(max_chunks)),
        gene_cluster_reduction_chunks_done = touch(f"{done_dir}/5_chosen_shared_genes/chunks.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    threads: 1
    resources:
        mem_mb = min(16000, max_mem * 1024),
        runtime = 180
    params:
        gene_cluster_reduction_chunks_folder = f"{output_directory}/5_chosen_shared_genes/chunks",
        rusage = f'{benchmarks_dir}/5_make_gene_cluster_reduction_chunks.rusage',
    log:
        f'{log_dir}/5_chosen_shared_genes/make_chunks.log'
    benchmark:
        f'{benchmarks_dir}/5_make_gene_cluster_reduction_chunks.txt'
    shell:
        """
        rm -f {params.rusage}
        mkdir -p {params.gene_cluster_reduction_chunks_folder}
        {timed} {params.rusage} python {create_chunks} --input {input.clusters_dir} --output {params.gene_cluster_reduction_chunks_folder} --max-chunks {max_chunks} --type gene_cluster_reduction &> {log}
        """