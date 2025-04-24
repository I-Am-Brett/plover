explode_clusters = f'{snakemake_dir}/homology_detection/explode_clusters.py'
reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'

checkpoint mmseqs2_orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        done=touch(f'{done_dir}/2_shared_genes_detection/mmseqs2.done'),
    threads:
        32
    params:
        output_prefix = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog',
        mmseqs2_dir = f'{output_directory}/2_shared_genes_detection/mmseqs2',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 8, 8000),
        runtime = "2d",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{log_dir}/2_shared_genes_detection/mmseqs2.log'
    shell:
        """
        mkdir -p {params.mmseqs2_dir} 
        mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} tmp --threads {threads} &> {log}
        """

def determine_if_fast_or_full_homology_detection(wildcards):
    if f"{homology_search}" == "fast":
        return f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'
    else:
        return f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'

rule symlink_mmseqs2:
    input:
        f'{done_dir}/2_shared_genes_detection/mmseqs2.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        exit 1
        """

rule plm_cluster:
    input:
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        mmseqs2_done=f'{done_dir}/2_shared_genes_detection/mmseqs2.done'
    output:
        plm_cluster_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        prostt5_dir = f"{output_directory}/2_shared_genes_detection/plm/prostt5",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/results_db",
        output_tsv = f"{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 10000, 16000),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
    threads: 1,
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection/plm_cluster.log'
    shell:
        """
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.plm_dir}
        mkdir -p {params.prostt5_dir}
        mkdir -p {params.seq_db}
        mkdir -p {params.padded_seq_db}
        mkdir -p {params.results_db}

        # Download ProstT5
        foldseek databases ProstT5 weights {params.prostt5_dir} &> {log}
        echo 'ProstT5 downloaded' >> {log}

        # Create sequence database
        if [[ {use_gpus} == "true" ]]; then
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model weights --gpu {resources.gpus} >> {log}
        else
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model weights >> {log}
        fi
        echo 'Database created' >> {log}

        # Create padded sequence database
        foldseek makepaddedseqdb {params.seq_db}/db {params.padded_seq_db}/db_pad >> {log}
        echo 'Padded database created' >> {log}

        # Run foldseek search
        if [[ {use_gpus} == "true" ]]; then
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp --gpu {resources.gpus} >> {log}
        else
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp >> {log}
        fi
        echo 'Search done' >> {log}

        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} >> {log}
        """

rule reformat_plm_clusters:
    input:
        f'{done_dir}/2_shared_genes_detection/plm_cluster.done'
    output:
        done=touch(f'{done_dir}/2_shared_genes_detection/plm_cluster_reformat.done'),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_clusters.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        output_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_homolog_clusters.tsv',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 160, 4000),
    shell:
        """
        python {reformat_clusters} --input {params.plm_clusters} --starting-clusters {params.starting_clusters} --output-clusters {params.output_clusters} --output-csv {params.output_csv}
        """

rule symlink_plm:
    input:
        f'{done_dir}/2_shared_genes_detection/plm_cluster_reformat.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/plm/plm_homolog_clusters.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        """

rule homology_detection_finished:
    input:
        determine_if_fast_or_full_homology_detection
    output:
        touch(f'{done_dir}/3_final_homolog_clusters.done')