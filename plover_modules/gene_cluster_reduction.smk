subset_clusters = f'{snakemake_dir}/gene_cluster_reduction/subset_clusters.py'
filter_orfs_py = f'{snakemake_dir}/gene_cluster_reduction/overlapping_orfs.py'
create_chunks = f'{snakemake_dir}/gene_cluster_reduction/create_chunks.py'

rule reduce_cluster_count_choosing:
    input:
        plm_done = f"{output_directory}/done/3_all_shared_genes_seqs/explode_plm_clusters.done",
    output:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
        done=touch(f'{output_directory}/done/4_reduce_count_of_genes_for_analysis.done'),
    conda:
        f"pypy"
    log:
        f'{output_directory}/'+'logs/4_reduce_count_of_genes_for_analysis.log'
    resources:
        runtime = "2d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    threads:
        1
    params:
        cluster_dir = f'{output_directory}/3_all_shared_genes_seqs/3.3_final_clusters/clusters',
        cluster_file = f'{output_directory}/3_all_shared_genes_seqs/3.3_final_clusters/plm_to_genes.tsv',
        min_genes = min_genes,
    shell:
        """
        pypy {subset_clusters} --cluster-file {params.cluster_file} --cluster-fasta-files {params.cluster_dir} --min-covers {params.min_genes} --output-directory {output_directory} 2> {log}
        """

rule reduce_cluster_count_softlink:
    input:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
        done=f'{output_directory}/done/4_reduce_count_of_genes_for_analysis.done'
    output:
        done=touch(f'{output_directory}/done/5_chosen_shared_genes.done'),
        cluster_dir = directory(f'{output_directory}/5_chosen_shared_genes'),
    conda:
        "pypy"
    shell:
        """
        mkdir -p {output.cluster_dir}
        parallel -j1 'ln -nsf {{}} {output.cluster_dir}/$(basename {{}})' :::: {input.chosen_paths}
        """

# rule filter_out_overlapping_orfs:
#     input:
#         cluster_dir = f'{output_directory}/5_chosen_shared_genes'
#     output:
#         cluster_dir = directory(f'{output_directory}/done/5_overlapping_orfs_filtered.done')
#     conda:
#         f"pypy"
#     shell:
#         "python {filter_orfs_py} --input {input.cluster_dir} --output {output.cluster_dir} --chunk-size 400"

checkpoint create_chunks:
    input:
        done_file = f'{output_directory}/done/5_chosen_shared_genes.done',
    output:
        chunks = directory(f'{output_directory}/5.5_chosen_shared_genes_chunks')
    conda:
        f"{snakemake_envs}/subset_clusters.yml"
    params:
        cluster_dir = f'{output_directory}/5_chosen_shared_genes',
    shell:
        "python {create_chunks} --input {params.cluster_dir} --output {output.chunks} --chunk-size 400"

